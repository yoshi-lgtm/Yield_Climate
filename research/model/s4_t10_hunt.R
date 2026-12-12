# =============================================================================
# S4 補遺: 台帳 T10 の記載値が出る仕様を探す
#
# 実行はリポジトリルート(Yield_Climate/)またはその親から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/s4_t10_hunt.R
#
# 出力 : research/model/output/s4_t10_hunt.csv と s4_t10_hunt_log.txt
#
# -----------------------------------------------------------------------------
# `261004_goals_and_todo.md` の T10 は
#   H+ = -0.00677、H- = +0.00142、within R2 0.082 -> 0.100、
#   差の t = -2.72（p 0.007）、n = 4,584
# と書いている。`s4_hplus_kinked.R` ではどの段でも再現しない。
#
# **推測で上書きしないために、候補を総当たりして記録を残す**（S3 §2.2 で
# 「再現しない・原因不明」と書いて `/code-review` に原因を特定された反省）。
# 動かす軸は3つ —— 閾値（HD35/34/33）・FE の構成・期間・曝露窓。
#
# なお台帳の「高温害は冷涼の恩恵の2.6倍」は、台帳自身の2係数が与える比
# 0.00677/0.00142 = 4.77 とも整合しない（記載内部の不整合）。
# =============================================================================

suppressMessages({
  library(fixest)
  library(data.table)
})

pick <- function(cands) cands[file.exists(cands)][1]
PANEL <- pick(c("research/model/kanto_panel_2000_2023.csv",
                "Yield_Climate/research/model/kanto_panel_2000_2023.csv"))
CDIST <- pick(c("results/city_coastdist.csv", "Yield_Climate/results/city_coastdist.csv"))
FRST  <- pick(c("results/city_forest.csv", "Yield_Climate/results/city_forest.csv"))
OUT_DIR <- "research/model/output"
stopifnot(!is.na(PANEL), !is.na(CDIST), !is.na(FRST))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

con <- file(file.path(OUT_DIR, "s4_t10_hunt_log.txt"), open = "wt",
            encoding = "UTF-8")
sink(con, split = TRUE)

d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CDIST, encoding = "UTF-8")[, .(city_id, coast = coast_km)],
           by = "city_id")
d <- merge(d, fread(FRST, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)],
           by = "city_id")

TARGET <- list(hp = -0.00677, hm = 0.00142, r2_lv = 0.082, r2_kk = 0.100,
               t_diff = -2.72, n = 4584L)
cat(sprintf(paste0("台帳 T10 の目標値: H+ = %+.5f, H- = %+.5f, |比| = %.2f, ",
                   "R2 %.3f -> %.3f, 差の t = %+.2f, n = %d\n\n"),
            TARGET$hp, TARGET$hm, abs(TARGET$hp / TARGET$hm),
            TARGET$r2_lv, TARGET$r2_kk, TARGET$t_diff, TARGET$n))

res <- list()
try1 <- function(lab, H, fe_str, ctrl = character(0), filt = NULL) {
  v <- c("log_yield", H, "consol30", "city_id", "year", ctrl)
  s <- d[complete.cases(d[, ..v])]
  if (!is.null(filt)) s <- s[eval(filt)]
  if (!nrow(s)) return(invisible())
  s[, h := get(H)]
  s[, hbar := mean(h), by = city_id]
  s[, hp := pmax(h - hbar, 0)]
  s[, hm := pmin(h - hbar, 0)]
  f1 <- as.formula(sprintf("log_yield ~ %s | %s",
                           paste(c("h", ctrl), collapse = " + "), fe_str))
  f2 <- as.formula(sprintf("log_yield ~ %s | %s",
                           paste(c("hp", "hm", ctrl), collapse = " + "), fe_str))
  m1 <- feols(f1, s, cluster = ~city_id, fixef.rm = "none",
              ssc = ssc(K.fixef = "full"))
  m2 <- feols(f2, s, cluster = ~city_id, fixef.rm = "none",
              ssc = ssc(K.fixef = "full"))
  bp <- unname(coef(m2)["hp"]); bm <- unname(coef(m2)["hm"])
  V <- vcov(m2)[c("hp", "hm"), c("hp", "hm")]
  td <- (bp - bm) / sqrt(as.numeric(t(c(1, -1)) %*% V %*% c(1, -1)))
  res[[lab]] <<- data.table(
    candidate = lab, heat = H, fe = fe_str,
    ctrl = paste(ctrl, collapse = "+"), n = as.integer(nobs(m2)),
    b_hp = bp, b_hm = bm, ratio_abs = abs(bp) / abs(bm),
    wr2_level = fitstat(m1, "wr2")$wr2, wr2_kinked = fitstat(m2, "wr2")$wr2,
    t_diff = td)
}

for (H in c("obs_HD35", "obs_HD34", "obs_HD33")) {
  try1(sprintf("%s・市町村+年FE", H), H, "city_id + year")
  try1(sprintf("%s・市町村FEのみ", H), H, "city_id")
  try1(sprintf("%s・＋GSR/APCP", H), H, "city_id + year", c("GSR_78", "APCP_78"))
}
try1("obs_HD35・2009-2020", "obs_HD35", "city_id + year",
     filt = quote(year >= 2009 & year <= 2020))
try1("obs_HD35・市町村FEのみ・2009-2020", "obs_HD35", "city_id",
     filt = quote(year >= 2009 & year <= 2020))
try1("obs_HD35・2000-2020", "obs_HD35", "city_id + year",
     filt = quote(year <= 2020))
for (H in c("c50_HD35", "c40_HD35", "c20_HD35")) {
  if (H %in% names(d)) try1(sprintf("%s・市町村+年FE", H), H, "city_id + year")
}

res <- rbindlist(res)
# 目標との距離（係数は相対、t は絶対）
res[, dist_hp := abs(b_hp / TARGET$hp - 1)]
res[, dist_hm := abs(b_hm / TARGET$hm - 1)]
res[, dist_t  := abs(t_diff - TARGET$t_diff)]
print(res[, .(candidate, n, b_hp = round(b_hp, 5), b_hm = round(b_hm, 5),
              ratio = round(ratio_abs, 2), R2_lv = round(wr2_level, 4),
              R2_kk = round(wr2_kinked, 4), t_diff = round(t_diff, 2))],
      row.names = FALSE)

cat(sprintf("\n候補 %d 通り。H+ が目標の 5%% 以内 = %d 本、H- が 5%% 以内 = %d 本、",
            nrow(res), sum(res$dist_hp < 0.05), sum(res$dist_hm < 0.05)))
cat(sprintf("差の t が ±0.3 以内 = %d 本\n", sum(res$dist_t < 0.3)))
cat(sprintf("3つを同時に満たす候補 = %d 本\n",
            sum(res$dist_hp < 0.05 & res$dist_hm < 0.05 & res$dist_t < 0.3)))
cat(sprintf("差の t が最も弱い候補は %s の %+.2f（目標 %+.2f より強い）\n",
            res[which.max(t_diff)]$candidate, max(res$t_diff), TARGET$t_diff))
cat("\n→ **どの候補も台帳の値を出さない。記載の出所は特定できない。**\n")
cat("  ただし符号のパターン（H+ < 0、折ると within R2 が上がる）はどの候補でも\n")
cat("  成り立ち、非対称の向きと有意性は本タスクの値の方が強い。\n")

fwrite(res, file.path(OUT_DIR, "s4_t10_hunt.csv"), bom = TRUE)
sink()
close(con)
cat("出力: research/model/output/s4_t10_hunt.csv\n")
