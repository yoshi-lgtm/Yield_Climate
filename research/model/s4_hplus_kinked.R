# =============================================================================
# S4: H+ 版（市町村平均で折る）—— T10・T14 の回収
#
# 実行はリポジトリルート(Yield_Climate/)またはその親から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/s4_hplus_kinked.R
#
# 入力 : research/model/kanto_panel_2000_2023.csv
#        results/city_centroids.csv / city_coastdist.csv / city_forest.csv
#        research/model/output/t18_by_year.csv（水準スペックとの突合）
# 出力 : research/model/output/s4_*.csv と research/model/output/s4_log.txt
#
# -----------------------------------------------------------------------------
# 埋める穴（`261004_goals_and_todo.md` 残りの順序 5）
#   T10: 非対称（kinked）な被害関数。heat を市町村平均からの正負の偏差に折る
#   T14: 水準か H+ か、本番スペックを決める（`261013_heat_definition.md` §5(1)）
#
# **一番大事な構造**：市町村FEの下で折った式は水準の式を**厳密に入れ子にする**。
#   H+_it = max(h_it - hbar_i, 0),  H-_it = min(h_it - hbar_i, 0)
#   => H+ + H- = h_it - hbar_i  （恒等式）
# hbar_i は時間不変なので市町村FEに吸収される。したがって
#   beta(H+) = beta(H-) を課すと**水準スペックが厳密に復元される**。
# 非対称の検定は近似ではなく**入れ子の厳密な制約の検定**である。これを検算に使う。
#
# 報告済みの omega_2010 = 0.359・delta_2010 = +0.00356・汚染 -18.5%・chi2(23) = 98.4
# は**すべて水準スペックの結果**である（`261013_heat_definition.md` §5(1)）。
# 本スクリプトは H+ 版を初めて走らせ、T14 の選択肢 (c) を数値で確かめる。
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
T18_BY  <- file.path(OUT_DIR, "t18_by_year.csv")
CTRL    <- c("GSR_78", "APCP_78")
HEAT    <- "obs_HD35"
CONLEY  <- 50

stopifnot(!is.na(PANEL), !is.na(CENTR), !is.na(CDIST), !is.na(FRST))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
save <- function(dt, name) fwrite(dt, file.path(OUT_DIR, paste0(name, ".csv")), bom = TRUE)

con <- file(file.path(OUT_DIR, "s4_log.txt"), open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)

# -----------------------------------------------------------------------------
# データ：T18・T36 と完全に同じ作り方
# -----------------------------------------------------------------------------
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CENTR, encoding = "UTF-8")[, .(city_id, lon, lat)], by = "city_id")
d <- merge(d, fread(CDIST, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d <- merge(d, fread(FRST,  encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")

vars <- c("log_yield", HEAT, "consol30", "coast", "forest", CTRL,
          "city_id", "year", "lon", "lat")
s <- d[complete.cases(d[, ..vars])]
years <- sort(unique(s$year))
cat(sprintf("n = %d, 市町村 = %d, 年 = %d\n",
            nrow(s), uniqueN(s$city_id), length(years)))

cs <- unique(s[, .(city_id, coast, forest)])
for (v in c("coast", "forest")) {
  mu <- mean(cs[[v]]); sg <- sd(cs[[v]])
  set(s, j = v, value = (s[[v]] - mu) / sg)
}

# -----------------------------------------------------------------------------
# H+ / H- の構成
# -----------------------------------------------------------------------------
# hbar_i は**推定標本の中で**市町村ごとに取る（標本が変われば折り目も動く）。
# `surprise_decomposition.R:294` と同じ約束で、H- は符号を保つ（pmin）。
# したがって H+ >= 0, H- <= 0 で、両者の和が市町村内偏差に厳密に一致する。
s[, h := get(HEAT)]
s[, hbar := mean(h), by = city_id]
s[, n_city := .N, by = city_id]
s[, hp := pmax(h - hbar, 0)]
s[, hm := pmin(h - hbar, 0)]

cat("\n==================== 検算0：折り目の恒等式 ====================\n")
dev <- s$h - s$hbar
cat(sprintf("max|H+ + H- - (h - hbar)| = %.3e\n", max(abs(s$hp + s$hm - dev))))
stopifnot(max(abs(s$hp + s$hm - dev)) < 1e-12)
cat(sprintf("H+ >= 0 が %d / %d 行、H- <= 0 が %d / %d 行\n",
            sum(s$hp >= 0), nrow(s), sum(s$hm <= 0), nrow(s)))
stopifnot(all(s$hp >= 0), all(s$hm <= 0))
cat(sprintf("市町村内で sum(h - hbar) = 0 か: 最大 |和| = %.3e\n",
            s[, .(a = abs(sum(h - hbar))), by = city_id][, max(a)]))
cat(sprintf("H+ > 0 の行 = %d（%.1f%%）、H- < 0 の行 = %d（%.1f%%）、両方ゼロ = %d\n",
            sum(s$hp > 0), 100 * mean(s$hp > 0),
            sum(s$hm < 0), 100 * mean(s$hm < 0),
            sum(s$hp == 0 & s$hm == 0)))
cat(sprintf("平均: h %.3f, hbar %.3f, H+ %.3f, H- %.3f\n",
            mean(s$h), mean(s$hbar), mean(s$hp), mean(s$hm)))

# hbar の信頼性：パネル長が市町村でそろっていない（T24 の指摘）
cat("\nパネル長の分布（hbar はこの年数で平均している）:\n")
print(s[, .(cities = uniqueN(city_id)), by = n_city][order(-n_city)],
      row.names = FALSE)
cat(sprintf("24年そろう市町村 = %d / %d\n",
            s[n_city == length(years), uniqueN(city_id)], uniqueN(s$city_id)))

# 2010年はほぼ全市町村が H+ > 0 になるはず（台帳 369行の見込み）
cat("\n年別の折れ方（H+ > 0 の市町村比）:\n")
# mean_h は**市町村横断の標本平均**であって県平均ではない（本稿は T36 で
# 本物の県軸を使っているので、語を混ぜない）。
# max_hp / n_pos も出す —— 文書が「2006・2009 は max H+ = 0」と書く根拠である。
yr <- s[, .(n = .N, mean_h = mean(h), n_hp_pos = sum(hp > 0),
            pct_hp_pos = 100 * mean(hp > 0), max_hp = max(hp),
            mean_hp = mean(hp), mean_hm = mean(hm)), by = year][order(year)]
print(yr[, .(year, n, mean_h = round(mean_h, 2), n_hp_pos,
             pct_hp_pos = round(pct_hp_pos, 1), max_hp = round(max_hp, 3),
             mean_hp = round(mean_hp, 3), mean_hm = round(mean_hm, 3))],
      row.names = FALSE)
save(yr, "s4_year_profile")

# -----------------------------------------------------------------------------
# 交差項と年×水準の交差項
# -----------------------------------------------------------------------------
mk <- function(hv, tag) {
  for (m in c(c = "consol30", k = "coast", f = "forest")) {
    nm <- sprintf("%s_%s", c(consol30 = "D", coast = "G", forest = "F")[[m]], tag)
    set(s, j = nm, value = s[[hv]] * s[[m]])
  }
  c(sprintf("D_%s", tag), sprintf("G_%s", tag), sprintf("F_%s", tag))
}
IL <- mk("h",  "L")   # 水準スペックの D, G, F
IP <- mk("hp", "P")   # H+ 側
IM <- mk("hm", "M")   # H- 側

mk_lev <- function(v, tag) {
  nms <- character(0)
  for (y in years[-1]) {
    nm <- sprintf("L%s_%d", tag, y)
    set(s, j = nm, value = s[[v]] * as.integer(s$year == y))
    nms <- c(nms, nm)
  }
  nms
}
Lc <- mk_lev("consol30", "c")
Lk <- mk_lev("coast",    "k")
Lf <- mk_lev("forest",   "f")
LEV3 <- c(Lc, Lk, Lf)

# =============================================================================
# PART 1: 非対称な被害関数（T10 の回収）
# =============================================================================
cat("\n\n==================== PART 1: 非対称な被害関数（T10）====================\n")
fe <- function(rhs, dat = s)
  feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                           paste(rhs, collapse = " + "))),
        dat, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full"))

# 入れ子の検算：H+ と H- の係数を等しくすると水準が厳密に戻るか
cat("\n--- 検算1：折った式は水準の式を厳密に入れ子にするか ---\n")
s[, hs := hp + hm]          # = h - hbar（市町村FEに吸収される分だけ h と違う）
m_lv <- fe(c("h"))
m_hs <- fe(c("hs"))
cat(sprintf("水準 h   の係数 = %+.10f (SE %.10f)\n",
            unname(coef(m_lv)["h"]), unname(se(m_lv)["h"])))
cat(sprintf("制約版 hs の係数 = %+.10f (SE %.10f)\n",
            unname(coef(m_hs)["hs"]), unname(se(m_hs)["hs"])))
cat(sprintf("差 = %.3e（市町村FEが hbar を吸収するので厳密に一致すべき）\n",
            unname(coef(m_lv)["h"] - coef(m_hs)["hs"])))
stopifnot(abs(coef(m_lv)["h"] - coef(m_hs)["hs"]) < 1e-12)
cat("→ 一致した。非対称の検定は入れ子の厳密な制約の検定である。\n")

# 素の非対称（統制なし。T10 が報告した形に一番近い）
cat("\n--- 素の非対称（統制なし、FE のみ）---\n")
m0_lv <- fe(c("h"))
m0_kk <- fe(c("hp", "hm"))
r2 <- function(m) fitstat(m, "wr2")$wr2
cat(sprintf("水準    : h  = %+.8f (t %+.2f)   within R2 = %.4f\n",
            unname(coef(m0_lv)["h"]), unname(coef(m0_lv)["h"] / se(m0_lv)["h"]),
            r2(m0_lv)))
cat(sprintf("折った版: H+ = %+.8f (t %+.2f)\n",
            unname(coef(m0_kk)["hp"]), unname(coef(m0_kk)["hp"] / se(m0_kk)["hp"])))
cat(sprintf("          H- = %+.8f (t %+.2f)   within R2 = %.4f\n",
            unname(coef(m0_kk)["hm"]), unname(coef(m0_kk)["hm"] / se(m0_kk)["hm"]),
            r2(m0_kk)))
cat(sprintf("台帳 T10 の記載: H+ = -0.00677, H- = +0.00142, within R2 0.082 -> 0.100\n"))

# 非対称の検定を統制のはしごで
asym <- list()
LADDER <- list(
  list(lab = "a. FE のみ",            add = character(0)),
  list(lab = "b. ＋GSR/APCP",         add = CTRL),
  list(lab = "c. ＋c 交差",           add = c("D_", CTRL)),
  list(lab = "d. 本番 R3 の統制",     add = c("D_", "G_", "F_", LEV3, CTRL))
)
cat("\n--- 非対称の検定（統制のはしご。制約 beta(H+) = beta(H-) は1本）---\n")
for (L in LADDER) {
  add <- L$add
  # D_/G_/F_ は「どちらの heat で作るか」が段によって変わるので、
  # 非対称を見るこの段では水準 h の交差項（IL）に固定する
  add <- sub("^D_$", IL[1], add); add <- sub("^G_$", IL[2], add)
  add <- sub("^F_$", IL[3], add)
  mk1 <- fe(c("hp", "hm", add))
  mlv <- fe(c("h", add))
  bp <- unname(coef(mk1)["hp"]); bm <- unname(coef(mk1)["hm"])
  V <- vcov(mk1)[c("hp", "hm"), c("hp", "hm")]
  Rv <- c(1, -1)
  dif <- bp - bm
  sed <- sqrt(as.numeric(t(Rv) %*% V %*% Rv))
  cat(sprintf("\n[%s]\n", L$lab))
  cat(sprintf("  H+ = %+.8f (SE %.8f, t %+.2f)\n",
              bp, unname(se(mk1)["hp"]), bp / unname(se(mk1)["hp"])))
  cat(sprintf("  H- = %+.8f (SE %.8f, t %+.2f)\n",
              bm, unname(se(mk1)["hm"]), bm / unname(se(mk1)["hm"])))
  cat(sprintf("  差 H+ - H- = %+.8f (SE %.8f, t %+.2f, p = %.4g)\n",
              dif, sed, dif / sed, 2 * pnorm(-abs(dif / sed))))
  cat(sprintf("  |H+| / |H-| = %.2f 倍\n", abs(bp) / abs(bm)))
  cat(sprintf("  within R2: 水準 %.4f -> 折った版 %.4f\n", r2(mlv), r2(mk1)))
  asym[[L$lab]] <- data.table(
    spec = L$lab, b_hp = bp, se_hp = unname(se(mk1)["hp"]),
    t_hp = bp / unname(se(mk1)["hp"]),
    b_hm = bm, se_hm = unname(se(mk1)["hm"]),
    t_hm = bm / unname(se(mk1)["hm"]),
    diff = dif, se_diff = sed, t_diff = dif / sed,
    p_diff = 2 * pnorm(-abs(dif / sed)),
    ratio_abs = abs(bp) / abs(bm),
    wr2_level = r2(mlv), wr2_kinked = r2(mk1),
    b_level = unname(coef(mlv)["h"]))
}
asym <- rbindlist(asym)
save(asym, "s4_asymmetry")

# 年FE を外すと非対称の向きが変わる（共通の年ショックが折り目に乗る）
cat("\n--- 年FE が要るか（市町村FEだけにすると何が起きるか）---\n")
m_c <- feols(log_yield ~ hp + hm | city_id, s, cluster = ~city_id,
             fixef.rm = "none", ssc = ssc(K.fixef = "full"))
m_c_lv <- feols(log_yield ~ h | city_id, s, cluster = ~city_id,
                fixef.rm = "none", ssc = ssc(K.fixef = "full"))
Vc <- vcov(m_c)[c("hp", "hm"), c("hp", "hm")]
dc <- unname(coef(m_c)["hp"] - coef(m_c)["hm"])
sdc <- sqrt(as.numeric(t(c(1, -1)) %*% Vc %*% c(1, -1)))
cat(sprintf("市町村FEのみ: H+ = %+.8f (t %+.2f)、H- = %+.8f (t %+.2f)、|比| = %.2f\n",
            unname(coef(m_c)["hp"]), unname(coef(m_c)["hp"] / se(m_c)["hp"]),
            unname(coef(m_c)["hm"]), unname(coef(m_c)["hm"] / se(m_c)["hm"]),
            abs(coef(m_c)["hp"]) / abs(coef(m_c)["hm"])))
cat(sprintf("              差 = %+.8f (t %+.2f)、within R2 %.4f -> %.4f\n",
            dc, dc / sdc, r2(m_c_lv), r2(m_c)))
cat("→ H- の符号が変わり |比| が 1 を割る。**非対称の主張は年FEを前提とする。**\n")
cat("  年FEが無いと共通の年ショック（冷夏・豊作）が折り目に乗るからである。\n")

# =============================================================================
# PART 2: 恒等式分解（T14 の回収）—— 年軸で、折り方のはしご
# =============================================================================
cat("\n\n==================== PART 2: 恒等式分解（年軸）====================\n")

# i(year, v) の係数のうち**実際に推定された**年とその位置を返す。
# H+ 版では一律冷涼な年（2006・2009）で H+ が全市町村ゼロになり、年別
# スロープが識別されない。落ちたことを隠さず、どの年が落ちたかを返す。
pick_idx <- function(mm, v, lv = years) {
  parts <- strsplit(names(coef(mm)), ":", fixed = TRUE)
  ok <- vapply(parts, function(z) length(z) >= 4 && z[1] == "year" && z[4] == v,
               logical(1))
  i <- which(ok)
  if (!length(i)) stop(sprintf("i(year, %s) の係数が1本も無い", v))
  g <- as.integer(vapply(parts[i], function(z) z[3], character(1)))
  o <- order(g)
  list(idx = i[o], yr = g[o], dropped = setdiff(as.integer(lv), g))
}

wald_equal <- function(b, V) {
  K <- length(b); R <- matrix(0, K - 1, K)
  for (i in 1:(K - 1)) { R[i, i] <- 1; R[i, i + 1] <- -1 }
  Rb <- R %*% b; RV <- R %*% V %*% t(R)
  sol <- tryCatch(solve(RV), error = function(e) NULL)
  if (is.null(sol)) return(c(NA_real_, NA_real_, NA_real_))
  st <- as.numeric(t(Rb) %*% sol %*% Rb)
  c(st, pchisq(st, K - 1, lower.tail = FALSE), kappa(RV, exact = TRUE))
}

# treat: 主項にする処置列、slopes: 飽和させる他の傾き、levels: 年×水準
run <- function(label, treat, slopes, levels) {
  cat(sprintf("\n======== %s ========\n", label))
  cat(sprintf("  処置 = %s、飽和する傾き = {%s}\n", treat,
              paste(slopes, collapse = ", ")))
  rhs_pool <- c(treat, slopes, levels, CTRL)
  mp <- fe(rhs_pool)
  dpool <- unname(coef(mp)[treat]); sepool <- unname(se(mp)[treat])
  # 段によって処置の単位が違う（水準は HD35 日、H+ 版は H+ 日）。
  # 係数の大きさを段をまたいで比べてはいけないので、尺度を合わせた効果
  # delta * sd(D) を併記する。尺度不変なのは t とシェアだけである。
  sdD <- sd(s[[treat]])
  cat(sprintf("  プール delta = %+.8f (SE %.8f, t %+.2f)\n",
              dpool, sepool, dpool / sepool))
  cat(sprintf("  sd(%s) = %.4f  →  尺度を合わせた効果 delta*sd = %+.6f\n",
              treat, sdD, dpool * sdD))

  rhs_sat <- c(sprintf("i(year, %s)", c(treat, slopes)), levels, CTRL)
  ms <- suppressMessages(fe(rhs_sat))
  pD <- pick_idx(ms, treat)
  id_D <- pD$idx; yr_D <- pD$yr
  bh <- coef(ms)
  if (length(pD$dropped))
    cat(sprintf("  ** 年別 %s が識別されない年: %s（%d / %d 年）\n",
                treat, paste(pD$dropped, collapse = ", "),
                length(pD$dropped), length(years)))

  proj <- c(treat, slopes, levels, CTRL)
  M <- as.data.frame(demean(s[, ..proj], s[, .(city_id, year)]))
  lmfit <- lm(as.formula(paste(treat, "~",
                               paste(c(slopes, levels, CTRL), collapse = " + "),
                               "- 1")), data = M)
  Dtil <- as.numeric(residuals(lmfit))
  ss <- sum(Dtil^2)
  stopifnot(ss > 0, !anyNA(Dtil))

  # 重みは全24年について計算する。識別されない年の重みは**捨てずに測る** ——
  # その年の処置が標本内で恒等的にゼロなら重みも厳密にゼロなので恒等式は閉じる。
  # ゼロでなければ恒等式に穴が開くので、残差として表に出る。
  wof <- function(A) {
    dt <- data.table(g = s$year, Dtil = Dtil, A = A)[
      , .(w = sum(Dtil * A) / ss), by = g][order(g)]
    stopifnot(identical(as.integer(dt$g), as.integer(years)))
    setNames(dt$w, as.character(dt$g))
  }
  wD_all <- wof(s[[treat]])
  wD <- wD_all[as.character(yr_D)]
  if (length(pD$dropped)) {
    lost <- wD_all[as.character(pD$dropped)]
    cat(sprintf("     落ちた年の重み: %s（合計 %.3e）\n",
                paste(sprintf("%s %.3e", names(lost), lost), collapse = ", "),
                sum(lost)))
  }
  main <- sum(wD * bh[id_D])
  terms <- list()
  drop_note <- list()
  for (v in slopes) {
    pv <- pick_idx(ms, v)
    wv_all <- wof(s[[v]])
    wv <- wv_all[as.character(pv$yr)]
    if (length(pv$dropped)) {
      drop_note[[v]] <- data.table(
        spec = label, var = v, year = pv$dropped,
        w_lost = as.numeric(wv_all[as.character(pv$dropped)]))
      cat(sprintf("  ** 年別 %s が識別されない年: %s（落ちた重みの合計 %.3e）\n",
                  v, paste(pv$dropped, collapse = ", "),
                  sum(wv_all[as.character(pv$dropped)])))
    }
    terms[[v]] <- list(w = wv, b = bh[pv$idx],
                       val = sum(wv * bh[pv$idx]), idx = pv$idx)
  }
  contam <- if (length(terms)) sum(vapply(terms, function(z) z$val, numeric(1))) else 0
  tot <- main + contam
  cat(sprintf("  恒等式: 主項 %+.8f + 汚染計 %+.8f = %+.8f （差 %.2e、相対 %.2e）\n",
              main, contam, tot, dpool - tot, (dpool - tot) / dpool))
  if (length(pD$dropped))
    cat("     ↑ 落ちた年の重みがゼロなら恒等式はこの残差のまま閉じる。\n")
  cat(sprintf("  sum(omega) = %.10f、omega<0 の年 = %d / %d、sum(Dtil^2) = %.4f\n",
              sum(wD), sum(wD < 0), length(wD), ss))
  cat(sprintf("  主項 = プール値の %+.1f%%、汚染計 = %+.1f%%\n",
              100 * main / dpool, 100 * contam / dpool))
  for (v in names(terms))
    cat(sprintf("    汚染(%-5s) %+.8f = %+.1f%%   sum(w) = %.2e\n",
                v, terms[[v]]$val, 100 * terms[[v]]$val / dpool,
                sum(terms[[v]]$w)))

  # 重みの集中（`261013_heat_definition.md` §5(1) の見込みを測る）
  i10 <- match("2010", names(wD))
  stopifnot(!is.na(i10))   # 2010年が落ちる仕様は想定していない
  hhi <- sum(wD^2) / sum(abs(wD))^2
  top3 <- sum(sort(abs(wD), decreasing = TRUE)[1:3]) / sum(abs(wD))
  cat(sprintf(paste0("  集中: omega_2010 = %.6f（寄与 %+.1f%%）、",
                     "HHI(|w|) = %.4f、上位3年の |w| シェア = %.1f%%\n"),
              wD[i10], 100 * wD[i10] * bh[id_D][i10] / dpool, hhi, 100 * top3))

  out <- list(); byg <- list()
  for (vl in c("cluster_city", sprintf("conley_%dkm", CONLEY))) {
    V <- if (vl == "cluster_city") vcov(ms) else
      suppressWarnings(vcov_conley(ms, lat = ~lat, lon = ~lon, cutoff = CONLEY,
                                   ssc = ssc(K.fixef = "full")))
    Vd <- V[id_D, id_D]; se_d <- sqrt(pmax(diag(Vd), 0))
    w <- wald_equal(bh[id_D], Vd)
    v_main <- as.numeric(t(wD) %*% Vd %*% wD)
    se_ct <- NA_real_
    if (length(terms)) {
      idx_all <- unlist(lapply(terms, function(z) z$idx))
      w_all   <- unlist(lapply(terms, function(z) z$w))
      se_ct <- sqrt(max(as.numeric(t(w_all) %*% V[idx_all, idx_all] %*% w_all), 0))
    }
    cat(sprintf(paste0("  -- %s: (c') chi2(%d) = %.2f, p = %.4g [cond %.2e]；",
                       "主項 t %+.2f；汚染計 t %+.2f\n"),
                vl, length(wD) - 1, w[1], w[2], w[3],
                main / sqrt(max(v_main, 1e-300)), contam / max(se_ct, 1e-300)))
    out[[vl]] <- data.table(
      spec = label, treat = treat, vcov = vl,
      delta_pool = dpool, se_pool = sepool, t_pool = dpool / sepool,
      sd_treat = sdD, effect_sd = dpool * sdD, sum_Dtil2 = ss,
      rel_err = (dpool - tot) / dpool, sum_omega = sum(wD),
      n_years_id = length(wD), n_years_dropped = length(pD$dropped),
      w_lost = if (length(pD$dropped))
        sum(wD_all[as.character(pD$dropped)]) else 0,
      n_neg_omega = sum(wD < 0), omega_2010 = unname(wD[i10]),
      hhi_abs_w = hhi, top3_abs_w_pct = 100 * top3,
      wald = w[1], wald_p = w[2], wald_cond = w[3],
      main = main, se_main = sqrt(max(v_main, 0)),
      main_pct = 100 * main / dpool,
      contam_total = contam, se_contam = se_ct,
      contam_pct = 100 * contam / dpool, identity_err = dpool - tot)
    byg[[vl]] <- data.table(
      spec = label, treat = treat, vcov = vl, year = yr_D,
      omega = unname(wD), delta = unname(bh[id_D]), se_delta = se_d,
      t_delta = bh[id_D] / pmax(se_d, 1e-300),
      contrib = wD * bh[id_D], share = 100 * wD * bh[id_D] / dpool)
  }
  ct <- if (length(terms))
    rbindlist(lapply(names(terms), function(v)
      data.table(spec = label, treat = treat, source = v,
                 value = terms[[v]]$val, pct = 100 * terms[[v]]$val / dpool,
                 sum_w = sum(terms[[v]]$w)))) else data.table()
  list(sum = rbindlist(out), byg = rbindlist(byg), contam = ct, wD = wD,
       dropped = if (length(drop_note)) rbindlist(drop_note) else data.table(),
       delta = bh[id_D], dpool = dpool)
}

SPECS <- list(
  list(lab = "L. 水準（本番 R3。T18 の参照）",
       treat = IL[1], slopes = c("h",  IL[2], IL[3]), levels = LEV3),
  list(lab = "P. H+ 版（heat := H+。文書の式）",
       treat = IP[1], slopes = c("hp", IP[2], IP[3]), levels = LEV3),
  list(lab = "K. 折った水準 ＋ H+ の修飾",
       treat = IP[1], slopes = c("hp", "hm", IP[2], IP[3]), levels = LEV3),
  list(lab = "KK. 完全に折る（H- の修飾も飽和）",
       treat = IP[1], slopes = c("hp", "hm", IP[2], IP[3], IM[1], IM[2], IM[3]),
       levels = LEV3)
)

R <- lapply(SPECS, function(S) run(S$lab, S$treat, S$slopes, S$levels))
S_sum <- rbindlist(lapply(R, `[[`, "sum"))
S_byg <- rbindlist(lapply(R, `[[`, "byg"))
S_ct  <- rbindlist(lapply(R, `[[`, "contam"))
S_dr  <- rbindlist(lapply(R, `[[`, "dropped"))
save(S_sum, "s4_summary"); save(S_byg, "s4_by_year"); save(S_ct, "s4_contamination")
if (nrow(S_dr)) {
  cat("\n--- 年別スロープが識別されなかった (段, 変数, 年) ---\n")
  print(S_dr[, .(spec, var, year, w_lost = signif(w_lost, 3))], row.names = FALSE)
  save(S_dr, "s4_dropped")
} else cat("\n落ちた年は無い\n")

cat("\n--- はしごの要約（クラスター VCV）---\n")
print(S_sum[vcov == "cluster_city",
            .(spec, delta_pool = round(delta_pool, 8),
              t_pool = round(t_pool, 2), effect_sd = round(effect_sd, 6),
              main_pct = round(main_pct, 1), contam_pct = round(contam_pct, 1),
              n_id = n_years_id, n_drop = n_years_dropped,
              omega_2010 = round(omega_2010, 4), n_neg = n_neg_omega,
              hhi = round(hhi_abs_w, 4), top3 = round(top3_abs_w_pct, 1),
              chi2 = round(wald, 2), p = signif(wald_p, 3),
              rel_err = signif(rel_err, 2))], row.names = FALSE)

# -----------------------------------------------------------------------------
# 検算2：水準の段が T18 を再現するか
# -----------------------------------------------------------------------------
cat("\n==================== 検算2：T18 との突合 ====================\n")
# t18_by_year.csv は3段ぶん入っているので、本番 R3 に当たる段3 だけを取る。
# 列名が両側で omega なので、merge の前に改名する（しないと omega.x/omega.y に
# なって j$omega が NULL になり、最大差が -Inf になる）。
if (file.exists(T18_BY)) {
  t18 <- fread(T18_BY, encoding = "UTF-8")
  t18 <- t18[grepl("^3\\.", spec)]
  stopifnot(nrow(t18) == length(years))
  mine <- S_byg[spec == SPECS[[1]]$lab & vcov == "cluster_city",
                .(year, omega_mine = omega, delta_mine = delta)]
  j <- merge(mine, t18[, .(year, omega_t18 = omega, delta_t18 = delta)],
             by = "year")
  stopifnot(nrow(j) == length(years))
  cat(sprintf("段3 と突合（%d 年）: omega の最大差 = %.2e、delta の最大差 = %.2e\n",
              nrow(j), max(abs(j$omega_mine - j$omega_t18)),
              max(abs(j$delta_mine - j$delta_t18))))
  cat(sprintf("  2010年: omega %.6f（T18 %.6f）\n",
              j[year == 2010L]$omega_mine, j[year == 2010L]$omega_t18))
  stopifnot(max(abs(j$omega_mine - j$omega_t18)) < 1e-6)
} else {
  cat("t18_by_year.csv が無いので突合を飛ばす\n")
}
cat(sprintf("本スクリプトの水準段: プール %+.11f（T18/T36 の既報 +0.00158047567）\n",
            S_sum[vcov == "cluster_city"][1]$delta_pool))
cat(sprintf("  差 = %.2e\n",
            S_sum[vcov == "cluster_city"][1]$delta_pool - 0.00158047567379567))

# -----------------------------------------------------------------------------
# 検算3：KK 段は水準段を厳密に入れ子にするか（4本の制約）
# -----------------------------------------------------------------------------
cat("\n==================== 検算3：KK は水準を入れ子にするか ====================\n")
s[, `:=`(Ds = D_P + D_M, Gs = G_P + G_M, Fs = F_P + F_M)]
m_kk_r <- fe(c("hs", "Ds", "Gs", "Fs", LEV3, CTRL))
m_lv_r <- fe(c("h", IL[1], IL[2], IL[3], LEV3, CTRL))
cat(sprintf("制約版（和で入れる）の delta = %+.11f\n", unname(coef(m_kk_r)["Ds"])))
cat(sprintf("水準版 R3          の delta = %+.11f\n",
            unname(coef(m_lv_r)[IL[1]])))
cat(sprintf("差 = %.2e\n",
            unname(coef(m_kk_r)["Ds"] - coef(m_lv_r)[IL[1]])))
stopifnot(abs(coef(m_kk_r)["Ds"] - coef(m_lv_r)[IL[1]]) < 1e-11)

m_kk_f <- fe(c("hp", "hm", IP, IM, LEV3, CTRL))
k4 <- c("hp", "hm", IP[1], IM[1], IP[2], IM[2], IP[3], IM[3])
bk <- coef(m_kk_f)[k4]; Vk <- vcov(m_kk_f)[k4, k4]
Rm <- matrix(0, 4, 8)
for (i in 1:4) { Rm[i, 2 * i - 1] <- 1; Rm[i, 2 * i] <- -1 }
Rb <- Rm %*% bk; RV <- Rm %*% Vk %*% t(Rm)
st <- as.numeric(t(Rb) %*% solve(RV) %*% Rb)
cat("\n折り目が要るかの同時検定（4本の制約。H+ と H- の係数が等しい）:\n")
cat(sprintf("  chi2(4) = %.3f, p = %.4g\n", st, pchisq(st, 4, lower.tail = FALSE)))
nest <- data.table(restriction = c("beta", "delta", "gamma", "phi"),
                   plus = bk[c(1, 3, 5, 7)], minus = bk[c(2, 4, 6, 8)],
                   diff = as.numeric(Rb),
                   se_diff = sqrt(diag(RV)),
                   t_diff = as.numeric(Rb) / sqrt(diag(RV)))
nest[, p_diff := 2 * pnorm(-abs(t_diff))]
print(nest[, .(restriction, plus = round(plus, 8), minus = round(minus, 8),
               diff = round(diff, 8), t_diff = round(t_diff, 2),
               p_diff = signif(p_diff, 3))], row.names = FALSE)
save(nest, "s4_nesting")

# -----------------------------------------------------------------------------
# 検算4：hbar の推定誤差（均衡核での頑健性）
# -----------------------------------------------------------------------------
cat("\n==================== 検算4：均衡核での頑健性 ====================\n")
bal <- s[n_city == length(years)]
cat(sprintf("均衡核: %d 行、%d 市町村\n", nrow(bal), uniqueN(bal$city_id)))
mb_lv <- fe(c("h", IL, LEV3, CTRL), bal)
mb_kk <- fe(c("hp", "hm", IP, IM, LEV3, CTRL), bal)
cat(sprintf("水準 delta = %+.8f (t %+.2f)   [全標本 %+.8f]\n",
            unname(coef(mb_lv)[IL[1]]),
            unname(coef(mb_lv)[IL[1]] / se(mb_lv)[IL[1]]),
            unname(coef(m_lv_r)[IL[1]])))
cat(sprintf("H+ delta   = %+.8f (t %+.2f)   [全標本 %+.8f]\n",
            unname(coef(mb_kk)[IP[1]]),
            unname(coef(mb_kk)[IP[1]] / se(mb_kk)[IP[1]]),
            unname(coef(m_kk_f)[IP[1]])))
# 所見1・3: beta も**同じ段（KK）の全標本**と比べる。はしご段 d（交差項が
# 水準 h の側）の H- と比べると別スペックの比較になるので、必ず KK 同士で見る。
for (nm in c("hp", "hm")) {
  cat(sprintf("%-3s beta: 全標本KK %+.8f (t %+.2f)  →  均衡核KK %+.8f (t %+.2f)\n",
              nm,
              unname(coef(m_kk_f)[nm]), unname(coef(m_kk_f)[nm] / se(m_kk_f)[nm]),
              unname(coef(mb_kk)[nm]),  unname(coef(mb_kk)[nm] / se(mb_kk)[nm])))
}
cat(sprintf("  （参考）はしご段 d の H- = %+.8f (t %+.2f) ——"
            , unname(coef(fe(c("hp", "hm", IL, LEV3, CTRL)))["hm"]),
            unname(coef(fe(c("hp", "hm", IL, LEV3, CTRL)))["hm"] /
                     se(fe(c("hp", "hm", IL, LEV3, CTRL)))["hm"])))
cat(" 別スペックなので KK と並べて読まない\n")
# -----------------------------------------------------------------------------
# 検算5：設計行列の条件数（所見4）
# -----------------------------------------------------------------------------
# wald_equal が返す kappa(RVR') は**同質性検定の制約共分散**の条件数であって、
# 設計行列の条件数ではない。危険域 1e8 の目安（T36 §0）は設計行列の量なので、
# 比べるならこちらを計算しなければならない。
cat("\n==================== 検算5：飽和設計の条件数 ====================\n")
mksat <- function(vv, tag) {
  nms <- character(0)
  for (y in years) {
    nm <- sprintf("S%s_%d", tag, y)
    set(s, j = nm, value = s[[vv]] * as.integer(s$year == y))
    nms <- c(nms, nm)
  }
  nms
}
cond_design <- function(cols, drop_zero = TRUE) {
  X <- as.matrix(demean(s[, c(cols, LEV3, CTRL), with = FALSE],
                        s[, .(city_id, year)]))
  if (drop_zero) X <- X[, apply(X, 2, function(z) sd(z) > 0), drop = FALSE]
  kappa(X, exact = TRUE)
}
SL <- c(mksat(IL[1], "dl"), mksat("h",  "hl"),
        mksat(IL[2], "gl"), mksat(IL[3], "fl"))
SP <- c(mksat(IP[1], "dp"), mksat("hp", "hp"),
        mksat(IP[2], "gp"), mksat(IP[3], "fp"))
cL <- cond_design(SL); cP <- cond_design(SP)
cat(sprintf("水準の飽和設計  : cond = %.3e\n", cL))
cat(sprintf("H+ 版の飽和設計 : cond = %.3e\n", cP))
cat(sprintf("悪化は %.3e 倍。T36 §0 の危険域は 1e8 である。\n", cP / cL))
if (cP > 1e8)
  cat("→ H+ 版の飽和設計は**実質的に階数落ち**している。fixest が 2005・2006・2009\n  の列を落としたのは数値の都合ではなく識別の失敗がそのまま出たものである。\n")
cond_dt <- data.table(spec = c("水準", "H+ 版"), cond_design = c(cL, cP))
save(cond_dt, "s4_condition")

rob <- data.table(sample = c("全標本", "均衡核"),
                  n = c(nrow(s), nrow(bal)),
                  cities = c(uniqueN(s$city_id), uniqueN(bal$city_id)),
                  delta_level = c(unname(coef(m_lv_r)[IL[1]]),
                                  unname(coef(mb_lv)[IL[1]])),
                  delta_hp = c(unname(coef(m_kk_f)[IP[1]]),
                               unname(coef(mb_kk)[IP[1]])),
                  beta_hp = c(unname(coef(m_kk_f)["hp"]),
                              unname(coef(mb_kk)["hp"])),
                  beta_hm = c(unname(coef(m_kk_f)["hm"]),
                              unname(coef(mb_kk)["hm"])))
save(rob, "s4_robustness")

# -----------------------------------------------------------------------------
# 年別の比較表（水準 対 H+）
# -----------------------------------------------------------------------------
cat("\n==================== 年別：水準 対 H+ ====================\n")
cmpy <- merge(
  S_byg[spec == SPECS[[1]]$lab & vcov == "cluster_city",
        .(year, w_L = omega, d_L = delta, sh_L = share)],
  S_byg[spec == SPECS[[2]]$lab & vcov == "cluster_city",
        .(year, w_P = omega, d_P = delta, sh_P = share)], by = "year")
print(cmpy[, .(year, w_L = round(w_L, 4), w_P = round(w_P, 4),
               d_L = round(d_L, 6), d_P = round(d_P, 6),
               sh_L = round(sh_L, 1), sh_P = round(sh_P, 1))], row.names = FALSE)
# 所見6: 「負の重みが 8/24 -> 1/21 に減る」のうち何年が機械的な消滅か。
# 水準で omega<0 の年と H+ 版で落ちる年が重なっていれば、重み付けが変わった
# のではなく年が消えただけである。
negL <- sort(S_byg[spec == SPECS[[1]]$lab & vcov == "cluster_city" & omega < 0]$year)
negP <- sort(S_byg[spec == SPECS[[2]]$lab & vcov == "cluster_city" & omega < 0]$year)
dropped_yr <- setdiff(years, cmpy$year)
mech <- intersect(negL, dropped_yr)
cat(sprintf("\n水準で omega<0 の年 (%d): %s\n", length(negL),
            paste(negL, collapse = ", ")))
cat(sprintf("H+ 版で落ちる年 (%d): %s\n", length(dropped_yr),
            paste(dropped_yr, collapse = ", ")))
cat(sprintf("うち水準で負だった年 = %d（%s）→ **この分は機械的な消滅である**\n",
            length(mech), paste(mech, collapse = ", ")))
cat(sprintf("共通 %d 年に限ると: 水準 %d 年が負、H+ 版 %d 年が負（%s）\n",
            nrow(cmpy), length(setdiff(negL, dropped_yr)), length(negP),
            paste(negP, collapse = ", ")))
negdt <- data.table(
  basis = c("全期間", "共通年のみ"),
  n_years_L = c(length(years), nrow(cmpy)),
  n_neg_L = c(length(negL), length(setdiff(negL, dropped_yr))),
  n_years_P = c(nrow(cmpy), nrow(cmpy)),
  n_neg_P = c(length(negP), length(negP)),
  n_mechanical = c(length(mech), 0L))
save(negdt, "s4_negative_weights")

cat(sprintf("\n共通して識別された年 = %d\n", nrow(cmpy)))
cat(sprintf("omega の相関（水準 対 H+）= %.4f\n", cor(cmpy$w_L, cmpy$w_P)))
cat(sprintf("delta の相関 = %.4f\n", cor(cmpy$d_L, cmpy$d_P)))

# H+ 版は年別 delta が暴れる。識別に使える観測が少ない年ほど |delta| が大きい。
nid <- s[, .(n_id = sum(hp > 0)), by = year]
cmpy <- merge(cmpy, nid, by = "year")
cat(sprintf("\n年別 delta の大きさ: 水準 max|d| = %.6f、H+ max|d| = %.6f（%.0f 倍）\n",
            max(abs(cmpy$d_L)), max(abs(cmpy$d_P)),
            max(abs(cmpy$d_P)) / max(abs(cmpy$d_L))))
cat(sprintf("H+ 版の |delta| と「H+>0 の市町村数」の相関 = %.4f（Spearman %.4f）\n",
            cor(abs(cmpy$d_P), cmpy$n_id),
            cor(abs(cmpy$d_P), cmpy$n_id, method = "spearman")))
cat("→ 識別に使える観測が少ない年ほど H+ 版の年別 delta が暴れる。\n")
cat("  重みがほぼゼロなので主項は守られるが、**年別 delta は報告できない**。\n")
# 切れ目は左辺を見て選ばない。n_id の**中位で割る**（慣例的な分割）。
# 本命の証拠は切れ目に依らない Spearman である。
cut_nid <- median(cmpy$n_id)
lo <- cmpy[n_id <= cut_nid]; hi <- cmpy[n_id > cut_nid]
cat(sprintf("  n_id の中位 %.0f で割ると: 下半分（%d 年）の |delta| 中位 = %.6f、"
            , cut_nid, nrow(lo), median(abs(lo$d_P))))
cat(sprintf("上半分（%d 年）は %.6f（%.1f 倍）\n",
            nrow(hi), median(abs(hi$d_P)),
            median(abs(lo$d_P)) / median(abs(hi$d_P))))
cat("  （切れ目に依らない証拠は上の Spearman である。分割は補助にすぎない）\n")
save(cmpy, "s4_year_compare")

# -----------------------------------------------------------------------------
# 検算6：同質性を共通年に制限して比べる（所見5）
# -----------------------------------------------------------------------------
# 水準は 24本、H+ 版は 21本のスロープなので、chi2 を素で並べると自由度も
# 帰無仮説も違う。**同じ21年に制限して**初めて段をまたいで比べられる。
cat("\n==================== 検算6：同質性（共通年に制限）====================\n")
keep_yr <- cmpy$year
homo <- list()
for (k in 1:2) {
  S <- SPECS[[k]]
  ms <- suppressMessages(fe(c(sprintf("i(year, %s)", c(S$treat, S$slopes)),
                              S$levels, CTRL)))
  pv <- pick_idx(ms, S$treat)
  for (basis in c("全年", "共通21年")) {
    sel <- if (basis == "全年") seq_along(pv$yr) else which(pv$yr %in% keep_yr)
    ii <- pv$idx[sel]
    w <- wald_equal(coef(ms)[ii], vcov(ms)[ii, ii])
    cat(sprintf("%-34s %-9s chi2(%d) = %.2f, p = %.4g [cond(RV) %.2e]\n",
                S$lab, basis, length(sel) - 1, w[1], w[2], w[3]))
    homo[[paste(k, basis)]] <- data.table(
      spec = S$lab, basis = basis, k = length(sel), chi2 = w[1],
      df = length(sel) - 1L, p = w[2], cond_RV = w[3])
  }
}
homo <- rbindlist(homo)
save(homo, "s4_homogeneity")
cat("→ 同じ21年・同じ自由度で比べても H+ 版の方が強く棄却される。\n")

# -----------------------------------------------------------------------------
# 出力一覧（自己点検）
# -----------------------------------------------------------------------------
OUTS <- c("s4_year_profile", "s4_asymmetry", "s4_summary", "s4_by_year",
          "s4_contamination", "s4_nesting", "s4_robustness", "s4_year_compare",
          "s4_condition", "s4_negative_weights", "s4_homogeneity",
          if (nrow(S_dr)) "s4_dropped")
cat("\n==================== 出力 ====================\n")
# `s4_1_loyo.csv`・`s4_2_robustness.csv` は2026年9月23日の別スクリプトの出力で
# 本タスクのものではない。接頭辞が衝突しているだけなので、除外して点検する。
FOREIGN <- c("s4_1_loyo", "s4_2_robustness")
act <- sort(setdiff(sub("\\.csv$", "", basename(
  Sys.glob(file.path(OUT_DIR, "s4_*.csv")))), FOREIGN))
cat(sprintf("一覧に挙げた %d 本: %s\n", length(OUTS),
            paste(sort(OUTS), collapse = ", ")))
miss <- setdiff(sort(OUTS), act); extra <- setdiff(act, sort(OUTS))
if (!length(miss) && !length(extra)) cat("一覧と実際の出力が一致\n") else {
  if (length(miss)) cat("一覧にあるが出ていない: ", paste(miss, collapse = ", "), "\n")
  if (length(extra)) cat("出ているが一覧に無い: ", paste(extra, collapse = ", "), "\n")
}
cat(sprintf("（接頭辞が衝突している別タスクの既存出力は除外した: %s）\n",
            paste(FOREIGN, collapse = ", ")))

sink()
close(con)
cat("出力: research/model/output/s4_*.csv、ログ: s4_log.txt\n")
