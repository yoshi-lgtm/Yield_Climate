# =============================================================================
# S3: 作り直した曝露の検証
#
# 実行はリポジトリルート(Yield_Climate/)またはその親から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/s3_exposure_check.R
#
# 入力 : research/model/kanto_panel_2000_2023.csv（`06phenology_heat.py` で拡張）
#        results/city_centroids.csv / city_coastdist.csv / city_forest.csv
# 出力 : research/model/output/s3_*.csv と research/model/output/s3_log.txt
#
# -----------------------------------------------------------------------------
# `261004_goals_and_todo.md` 残りの順序 4。3つの納品物を検証する。
#   ① 用量依存が「日数が超過の大きさを捨てていること」の産物なら、度日版で
#      曲率が消えるはずである。T22 PART 3 と**同一スペック**で当てる
#   ② 日数ビン格子で恒等式が閉じるか（HD{c} = sum_{b>=c} mb_b）を R 側でも確認
#      —— 構築した Python とは独立の経路で検算する
#   ③ Hansen (1999) の Assumption 7/8（閾値変数が連続で、閾値に正の密度）を
#      満たす曝露があるか。整数 HD35 は満たさない
#
# **推定の本体は本スクリプトの仕事ではない。** 第1段a/b（T34a・T34b）の
# 恒等式の第4軸と、T33 の閾値回帰は別タスクである。ここでは
# 「作り直した曝露が仕様どおりか」と「① の答え」だけを出す。
# =============================================================================

suppressMessages({
  library(fixest)
  library(data.table)
})

pick <- function(cands) cands[file.exists(cands)][1]
PANEL <- pick(c("research/model/kanto_panel_2000_2023.csv",
                "Yield_Climate/research/model/kanto_panel_2000_2023.csv"))
CENTR <- pick(c("results/city_centroids.csv", "Yield_Climate/results/city_centroids.csv"))
CDIST <- pick(c("results/city_coastdist.csv", "Yield_Climate/results/city_coastdist.csv"))
FRST  <- pick(c("results/city_forest.csv", "Yield_Climate/results/city_forest.csv"))
OUT_DIR <- "research/model/output"
CTRL   <- c("GSR_78", "APCP_78")

stopifnot(!is.na(PANEL), !is.na(CENTR), !is.na(CDIST), !is.na(FRST))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
save <- function(dt, name) fwrite(dt, file.path(OUT_DIR, paste0(name, ".csv")), bom = TRUE)

con <- file(file.path(OUT_DIR, "s3_log.txt"), open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)

# 日数ビンの切れ目（`06phenology_heat.py` の DAY_BIN_EDGES と一致させる）
EDGES <- c(12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 33, 34, 35, 36, 38)
mb_names <- function(pref = "obs_") {
  c(sprintf("%smb_below_%d", pref, EDGES[1]),
    sprintf("%smb_%d_%d", pref, EDGES[-length(EDGES)], EDGES[-1]),
    sprintf("%smb_%dplus", pref, EDGES[length(EDGES)]),
    sprintf("%smb_nan", pref))
}
mb_ge <- function(c0, pref = "obs_") {
  lo <- EDGES[-length(EDGES)]; hi <- EDGES[-1]
  c(sprintf("%smb_%d_%d", pref, lo[lo >= c0], hi[lo >= c0]),
    sprintf("%smb_%dplus", pref, EDGES[length(EDGES)]))
}

d0 <- fread(PANEL, encoding = "UTF-8")
d0 <- merge(d0, fread(CENTR, encoding = "UTF-8")[, .(city_id, lon, lat)], by = "city_id")
d0 <- merge(d0, fread(CDIST, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d0 <- merge(d0, fread(FRST , encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")
cat(sprintf("パネル: %d 行 × %d 列\n", nrow(d0), ncol(d0)))

# =============================================================================
# 検算1：日数ビンの恒等式（Python とは独立の経路）
# =============================================================================
cat("\n==================== 検算1：日数ビンの恒等式 ====================\n")
id1 <- rbindlist(lapply(c(33L, 34L, 35L), function(c0) {
  hd <- d0[[sprintf("obs_HD%d", c0)]]
  s <- rowSums(as.matrix(d0[, mb_ge(c0), with = FALSE]))
  ok <- is.finite(hd) & is.finite(s)
  data.table(threshold = c0, n_cmp = sum(ok), n_bins = length(mb_ge(c0)),
             max_abs_diff = max(abs(s[ok] - hd[ok])),
             n_mismatch = sum(abs(s[ok] - hd[ok]) > 0))
}))
print(id1, row.names = FALSE)
stopifnot(all(id1$max_abs_diff == 0))

# rowSums(na.rm = FALSE) なので、窓が張れない4行（obs_ 列が全欠測）は NA に
# なり ok から落ちる。na.rm = TRUE にすると全欠測の行の合計が 0 になって
# obs_n_days の欠測と見かけ上「一致」してしまうので、そうしてはいけない。
tot <- rowSums(as.matrix(d0[, mb_names(), with = FALSE]))
nd <- d0$obs_n_days
ok <- is.finite(tot) & is.finite(nd)
cat(sprintf(paste("sum_all mb_b（mb_nan 含む） = obs_n_days :",
                  "最大差 %.3e（%d 行で比較、不一致 %d 行。",
                  "窓が張れない %d 行は両辺とも欠測なので除く）\n"),
            max(abs(tot[ok] - nd[ok])), sum(ok),
            sum(abs(tot[ok] - nd[ok]) > 0), nrow(d0) - sum(ok)))
stopifnot(max(abs(tot[ok] - nd[ok])) == 0)
cat(sprintf("obs_mb_nan の合計 = %.0f 日（窓内に TMP_max の欠測は無い）\n",
            sum(d0$obs_mb_nan, na.rm = TRUE)))
save(id1, "s3_bin_identity")

# ビンごとの日数と、曝露が正の観測の所在
bp <- rbindlist(lapply(mb_names(), function(v)
  data.table(bin = sub("^obs_", "", v), mean_days = mean(d0[[v]], na.rm = TRUE),
             total_days = sum(d0[[v]], na.rm = TRUE),
             share_pct = 100 * sum(d0[[v]], na.rm = TRUE) /
               sum(d0$obs_n_days, na.rm = TRUE))))
cat("\n日数ビンの分布:\n")
print(bp[, .(bin, mean_days = round(mean_days, 4),
             total_days = round(total_days), share_pct = round(share_pct, 2))],
      row.names = FALSE)
save(bp, "s3_bin_profile")

# =============================================================================
# 検算2：既存の滞在時間ビンとは別の対象であること（§0.0 誤り1 の再確認）
# =============================================================================
cat("\n==================== 検算2：滞在時間ビン 対 日数ビン ====================\n")
res34 <- rowSums(as.matrix(d0[, c("obs_bin_34_36", "obs_bin_36_38",
                                  "obs_bin_38plus"), with = FALSE]))
day34 <- rowSums(as.matrix(d0[, mb_ge(34L), with = FALSE]))
cat(sprintf("34℃以上の**滞在時間**（既存 obs_bin_*）平均 = %.3f 日\n",
            mean(res34, na.rm = TRUE)))
cat(sprintf("34℃以上の**日数**（新 obs_mb_*）      平均 = %.3f 日 ＝ obs_HD34 %.3f\n",
            mean(day34, na.rm = TRUE), mean(d0$obs_HD34, na.rm = TRUE)))
cat(sprintf("比 = %.2f 倍。日数 > 滞在時間 となる行 = %d / %d\n",
            mean(day34, na.rm = TRUE) / mean(res34, na.rm = TRUE),
            sum(day34 > res34, na.rm = TRUE), nrow(d0)))
cat("→ 別の対象を測っているので、切れ目の位置とは無関係に恒等式は閉じない。\n")
cat("  既存ビンの切れ目は 2℃刻みで 34 までしか無く、35 がそもそも無い。\n")

# =============================================================================
# 検算3：本番の主要数値が再生成後も動いていないか（端から端までの確認）
# =============================================================================
cat("\n==================== 検算3：本番 R3 のプール delta ====================\n")
prep <- function(H) {
  vars <- c("log_yield", H, "consol30", "coast", "forest", CTRL,
            "city_id", "year", "lon", "lat")
  s <- d0[complete.cases(d0[, ..vars])]
  cs <- unique(s[, .(city_id, coast, forest)])
  for (v in c("coast", "forest")) {
    mu <- mean(cs[[v]]); sg <- sd(cs[[v]])
    set(s, j = v, value = (s[[v]] - mu) / sg)
  }
  s[, h := get(H)]
  s[, D := h * consol30]; s[, G := h * coast]; s[, F_ := h * forest]
  s[, h2 := h^2]
  s[, D2 := h2 * consol30]; s[, G2 := h2 * coast]; s[, F2 := h2 * forest]
  yrs <- sort(unique(s$year))
  for (tg in c("c", "k", "f")) {
    v <- c(c = "consol30", k = "coast", f = "forest")[[tg]]
    for (y in yrs[-1]) set(s, j = sprintf("L%s_%d", tg, y),
                           value = s[[v]] * as.integer(s$year == y))
  }
  attr(s, "levels") <- unlist(lapply(c("c", "k", "f"),
                                     function(tg) sprintf("L%s_%d", tg, yrs[-1])))
  s
}
sh <- prep("obs_HD35"); LEV <- attr(sh, "levels")
f_lin <- function(LEV) as.formula(paste("log_yield ~ h + D + G + F_ +",
  paste(c(LEV, CTRL), collapse = " + "), "| city_id + year"))
m <- feols(f_lin(LEV), sh, cluster = ~city_id, fixef.rm = "none",
           ssc = ssc(K.fixef = "full"))
cat(sprintf("n = %d（既存文書は 4,584）\n", nobs(m)))
cat(sprintf("プール delta = %+.11f  （T18/T36 の既報 +0.00158047567）\n",
            unname(coef(m)["D"])))
cat(sprintf("差 = %.2e、SE = %.11f（既報 0.00091308）\n",
            unname(coef(m)["D"]) - 0.00158047567379567, unname(se(m)["D"])))
stopifnot(abs(unname(coef(m)["D"]) - 0.00158047567379567) < 1e-12)
cat("→ パネルの再生成は既存列を動かしていない。\n")

# =============================================================================
# ① 用量依存は「日数の非線形性」か —— T22 PART 3 と同一スペック
# =============================================================================
cat("\n\n==================== ① 度日版で曲率は消えるか ====================\n")
cat("スペックは T22 PART 3 と同一（本番 R3 ＋ 二次項4本）。h を取り替えるだけ。\n")
wald4 <- function(mm) {
  k <- grep("^(h2|D2|G2|F2)$", names(coef(mm)))
  stopifnot(length(k) == 4L)
  b <- coef(mm)[k]; V <- vcov(mm)[k, k]
  st <- as.numeric(t(b) %*% solve(V) %*% b) / 4
  c(F = st, p = pf(st, 4, mm$nobs - length(coef(mm)), lower.tail = FALSE))
}

MEAS <- c("obs_HD35", "obs_HT35", "obs_HDD35", "obs_HDD35_tmax",
          "obs_HD34", "obs_HT34", "obs_HDD34", "obs_HDD34_tmax",
          "obs_HD33", "obs_HT33", "obs_HDD33", "obs_HDD33_tmax")
UNIT <- c(HD = "日数", HT = "滞在時間(日)", HDD = "度日(正弦)",
          HDD_tmax = "度日(日最高)")
curv <- rbindlist(lapply(MEAS, function(H) {
  s <- prep(H); L <- attr(s, "levels")
  lin <- feols(f_lin(L), s, cluster = ~city_id, fixef.rm = "none",
               ssc = ssc(K.fixef = "full"))
  qua <- feols(as.formula(paste(
    "log_yield ~ h + h2 + D + D2 + G + G2 + F_ + F2 +",
    paste(c(L, CTRL), collapse = " + "), "| city_id + year")),
    s, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full"))
  w <- wald4(qua)
  b1 <- unname(coef(qua)["D"]); b2 <- unname(coef(qua)["D2"])
  hstar <- -b1 / (2 * b2)
  kind <- sub("^obs_(HD|HT|HDD)(\\d+)(_tmax)?$", "\\1\\3", H)
  data.table(
    measure = H, kind = kind, unit = unname(UNIT[kind]),
    threshold = as.integer(sub("^obs_(HD|HT|HDD)(\\d+).*$", "\\2", H)),
    n = nobs(lin), mean_h = mean(s$h), sd_h = sd(s$h),
    lin_D = unname(coef(lin)["D"]), lin_t = unname(coef(lin)["D"] / se(lin)["D"]),
    qua_D = b1, qua_D_t = b1 / unname(se(qua)["D"]),
    qua_D2 = b2, qua_D2_t = b2 / unname(se(qua)["D2"]),
    qua_G2_t = unname(coef(qua)["G2"] / se(qua)["G2"]),
    F_joint = w[["F"]], p_joint = w[["p"]],
    h_star = hstar, pct_above_hstar = 100 * mean(s$h > hstar))
}))
save(curv, "s3_curvature")

cat("\n--- 交差項の曲率 D2 = h^2 × consol30 ---\n")
print(curv[, .(measure, unit, mean_h = round(mean_h, 3),
               lin_t = round(lin_t, 2), D2_t = round(qua_D2_t, 2),
               F4 = round(F_joint, 2), p4 = signif(p_joint, 3),
               h_star = round(h_star, 2),
               above_pct = round(pct_above_hstar, 1))], row.names = FALSE)

cat("\n--- 閾値ごとに並べ替えて、日数版と度日版を直接比べる ---\n")
for (c0 in c(35L, 34L, 33L)) {
  z <- curv[threshold == c0]
  cat(sprintf("\n[%d℃]  D2 の t: ", c0))
  cat(paste(sprintf("%s %+.2f", z$kind, z$qua_D2_t), collapse = "   "))
  cat(sprintf("\n        h* の標本比: %s\n",
              paste(sprintf("%s %.1f%%", z$kind, z$pct_above_hstar),
                    collapse = "   ")))
}

cat("\n既報（T22 §4.2・§5）との突合: obs_HD35 の D2 の t は 2.65、h* = 5.62、\n")
cat(sprintf("本スクリプト: t = %+.2f、h* = %.2f\n",
            curv[measure == "obs_HD35"]$qua_D2_t,
            curv[measure == "obs_HD35"]$h_star))
cat(sprintf("HD34 の t（既報 4.44）= %+.2f、HD33 の t（既報 3.03）= %+.2f\n",
            curv[measure == "obs_HD34"]$qua_D2_t,
            curv[measure == "obs_HD33"]$qua_D2_t))

# =============================================================================
# ③ Hansen (1999) の Assumption 7/8 を満たす曝露はどれか
# =============================================================================
cat("\n\n==================== ③ T33 の前提（連続な閾値変数） ====================\n")
cont <- rbindlist(lapply(MEAS, function(H) {
  v <- d0[[H]]; v <- v[is.finite(v)]
  pos <- v[v > 0]
  data.table(measure = H, n = length(v), n_distinct = uniqueN(v),
             zero_pct = 100 * mean(v == 0),
             pos_distinct_pct = 100 * uniqueN(pos) / length(pos),
             max_tie_pos = max(table(pos)),
             mean = mean(v), sd = sd(v), max = max(v))
}))
print(cont[, .(measure, n_distinct, zero_pct = round(zero_pct, 1),
               pos_distinct_pct = round(pos_distinct_pct, 1),
               max_tie_pos, mean = round(mean, 3), max = round(max, 2))],
      row.names = FALSE)
save(cont, "s3_continuity")
cat("\nAssumption 7（q は連続分布で閾値に正の密度）・8（q_it = gamma を排除）は\n")
cat("整数の HD{c} では満たせない（異なる値が 30・61・72 個しかなく、同一値が多数）。\n")
cat("HT・HDD・HDD_tmax は**正の値がすべて一意**なので、gamma を正の領域に取る限り\n")
cat("両仮定を満たす。ただし**ゼロの点質量は残る**（HD と同じゼロ率）ので、\n")
cat("gamma の格子はゼロより上に取る必要がある。\n")

sink()
close(con)
cat("出力: research/model/output/s3_{bin_identity,bin_profile,curvature,continuity}.csv\n")
cat("ログ: research/model/output/s3_log.txt\n")
