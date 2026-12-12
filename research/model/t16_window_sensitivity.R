# =============================================================================
# T16: 窓の感度表（T13 を吸収。T14 は S4 で決着済み）
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t16_window_sensitivity.R
#
# 前提 : research/model/t16_build_windows.py を先に走らせること（fix_ と gdd_ を作る）
# 出力 : research/model/output/t16_{summary,by_year,contamination,controls,
#        identity,exposure,common_sample}.csv と t16_log.txt
#        （窓そのものと重なりの診断は t16_build_windows.py が出す:
#         t16_windows.csv, t16_window_overlap.csv）
#
# -----------------------------------------------------------------------------
# 問い（`261004_goals_and_todo.md` T16）
#
#   **重みの集中はどの窓でも起きるか。**
#
# $\omega_t$ 分解は恒等式なので窓の選択に依存しない。窓が動かすのは数値だけである。
# したがって T16 が測るのは「数値がどれだけ動くか」であって、分解の成否ではない。
#
# 窓の属性は3つあり、本タスクが動かすのは3つめである。
#
#   長さ                obs_n_days（都県別 43-62日）   … S1（c20/c40/c50）
#   置き場所            heading_doy が年ごとに動く      … T24（clim_）
#   アンカーの作り方    GDD 推定 ＋ 実測出穂期の補正    … **本タスク（gdd_）**
#
# あわせてコントロールの窓も揃える（旧 T13）。`GSR_78`・`APCP_78` は7-8月固定
# 暦月だが heat は登熟期窓なので、本番スペックで固定暦月を使い続ける理由はない。
# 「固定暦月の窓は出穂期のずれで測定誤差を生む」という本研究自身の主張が
# 日射・降水にも当てはまるからである。
#
# T14（水準か H+ か）は **2026年12月12日に S4 で決着済み**（(c) を採る）なので
# 本タスクは水準スペックだけを回す。`261212_hplus_kinked_S4.md` §0.11 を参照。
# =============================================================================

suppressMessages({
  library(fixest)
  library(data.table)
})

pick <- function(cands) { h <- cands[file.exists(cands)]; if (length(h)) h[1] else NA }
PANEL <- pick(c("research/model/kanto_panel_2000_2023.csv",
                "Yield_Climate/research/model/kanto_panel_2000_2023.csv"))
CDIST <- pick(c("results/city_coastdist.csv", "Yield_Climate/results/city_coastdist.csv"))
FRST  <- pick(c("results/city_forest.csv", "Yield_Climate/results/city_forest.csv"))
T16W  <- pick(c("research/model/output/t16_windows.csv"))
CLIM  <- pick(c("research/model/output/t24_clim_heat.csv"))
T18   <- pick(c("research/model/output/t18_by_year.csv"))
OUT_DIR <- "research/model/output"
stopifnot(!is.na(PANEL), !is.na(CDIST), !is.na(FRST))
if (is.na(T16W))
  stop("t16_windows.csv が無い。先に research/model/t16_build_windows.py を走らせる")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

con <- file(file.path(OUT_DIR, "t16_log.txt"), open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)
save_csv <- function(x, nm) fwrite(x, file.path(OUT_DIR, paste0(nm, ".csv")), bom = TRUE)

# -----------------------------------------------------------------------------
# データ
# -----------------------------------------------------------------------------
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CDIST, encoding = "UTF-8")[, .(city_id, coast = coast_km)],
           by = "city_id")
d <- merge(d, fread(FRST, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)],
           by = "city_id")
w16 <- fread(T16W, encoding = "UTF-8")
d <- merge(d, w16, by = c("city_id", "year"), all.x = TRUE)
if (!is.na(CLIM)) {
  cl <- fread(CLIM, encoding = "UTF-8")[, .(city_id, year, clim_HD35)]
  d <- merge(d, cl, by = c("city_id", "year"), all.x = TRUE)
}

# 窓の一覧。`ctrl_win` は窓ベースのコントロールが作れるか。
WINS <- list(
  list(tag = "fix_",  lab = "a. 固定暦月（7-8月・62日）",            ctrl_win = TRUE),
  list(tag = "gdd_",  lab = "b. GDD のみ（実測アンカーなし）",        ctrl_win = TRUE),
  list(tag = "obs_",  lab = "c. GDD ＋ 実測アンカー（本番）",         ctrl_win = TRUE),
  list(tag = "c40_",  lab = "d. 長さを40日に固定（S1）",              ctrl_win = TRUE),
  list(tag = "clim_", lab = "e. 置き場所を平年に固定（T24）",         ctrl_win = FALSE)
)
WINS <- Filter(function(z) paste0(z$tag, "HD35") %in% names(d), WINS)
cat("載せる窓:", paste(vapply(WINS, function(z) z$lab, ""), collapse = " / "), "\n")

CTRL_FIX <- c("GSR_78", "APCP_78")
BASE <- c("log_yield", "consol30", "coast", "forest", "city_id", "year")

# -----------------------------------------------------------------------------
# 曝露そのものの比較（回帰の前に）
# -----------------------------------------------------------------------------
cat("\n==================== 窓ごとの曝露 ====================\n")
# 標本は本番と同じ（obs_ と固定暦月コントロールで complete.cases を取った集合）
v0 <- c(BASE, "obs_HD35", CTRL_FIX)
s0 <- d[complete.cases(d[, ..v0])]
cat(sprintf("本番の推定標本: %d 行、%d 市町村、%d 年\n",
            nrow(s0), uniqueN(s0$city_id), uniqueN(s0$year)))
ex <- rbindlist(lapply(WINS, function(z) {
  h <- s0[[paste0(z$tag, "HD35")]]
  data.table(window = z$lab, n_ok = sum(is.finite(h)),
             mean = mean(h, na.rm = TRUE), sd = sd(h, na.rm = TRUE),
             zero_pct = 100 * mean(h == 0, na.rm = TRUE),
             max = max(h, na.rm = TRUE),
             corr_obs = cor(h, s0$obs_HD35, use = "complete.obs"))
}))
print(ex[, .(window, n_ok, mean = round(mean, 3), sd = round(sd, 3),
             zero_pct = round(zero_pct, 1), max,
             corr_obs = round(corr_obs, 4))], row.names = FALSE)
save_csv(ex, "t16_exposure")
cat("\n固定暦月(7-8月)は曝露が大きい。窓が違うだけでなく**測っている生育段階が違う**。\n")
cat("重なりは日数で測ってある（t16_build_windows.py の出力 t16_window_overlap.csv）——\n")
cat("出穂は**8月上旬**（中位 DOY 220）で、重なりは登熟期窓の 51.3%、固定暦窓の\n")
cat("59.0% は登熟期の外、登熟期の 24.12 日（主に9月）を取り落とす。\n")

# -----------------------------------------------------------------------------
# 推定の道具（S4 と同じ FWL 恒等式分解を年軸で回す）
# -----------------------------------------------------------------------------
pick_idx <- function(mm, v, lv) {
  pp <- strsplit(names(coef(mm)), ":", fixed = TRUE)
  ok <- vapply(pp, function(z) length(z) >= 4 && z[1] == "year" && z[4] == v,
               logical(1))
  i <- which(ok)
  g <- as.integer(vapply(pp[i], function(z) z[3], character(1)))
  o <- order(g)
  list(idx = i[o], yr = g[o], dropped = setdiff(lv, g))
}

wald_equal <- function(b, V) {
  K <- length(b)
  R <- matrix(0, K - 1, K)
  for (i in seq_len(K - 1)) { R[i, i] <- 1; R[i, i + 1] <- -1 }
  Rb <- R %*% b
  RV <- R %*% V %*% t(R)
  st <- as.numeric(t(Rb) %*% solve(RV) %*% Rb)
  c(st, pchisq(st, K - 1, lower.tail = FALSE), kappa(RV, exact = TRUE))
}

# -----------------------------------------------------------------------------
# 1セル分の推定（窓 × コントロールの揃え方）
# -----------------------------------------------------------------------------
run_cell <- function(z, ctrl_mode, keys = NULL) {
  tag <- z$tag
  H <- paste0(tag, "HD35")
  ctrl <- if (ctrl_mode == "窓ベース")
    c(paste0(tag, "GSR_rip"), paste0(tag, "APCP_rip")) else CTRL_FIX
  v <- c(BASE, H, ctrl)
  if (!all(v %in% names(d))) return(NULL)
  s <- d[complete.cases(d[, ..v])]
  # keys を渡すと**共通標本**に絞る。窓ごとに欠測が違うので（fix_ は出穂日が
  # 要らないので 4 行多い）、delta の差が窓由来か標本由来かを分けるのに要る。
  if (!is.null(keys)) s <- merge(s, keys, by = c("city_id", "year"))
  if (!nrow(s)) return(NULL)
  years <- sort(unique(s$year))

  # `coast`・`forest` は市町村単位で標準化する（本番と同じ）
  cs <- unique(s[, .(city_id, coast, forest)])
  for (x in c("coast", "forest")) {
    mu <- mean(cs[[x]]); sg <- sd(cs[[x]])
    set(s, j = x, value = (s[[x]] - mu) / sg)
  }
  s[, h := get(H)]
  s[, D := h * consol30][, G := h * coast][, F_ := h * forest]
  # 年 × 水準の交差項（本番 R3 と同じ 23本 × 3）
  lev <- character(0)
  for (p in c("consol30", "coast", "forest")) {
    tg <- c(consol30 = "Lc", coast = "Lk", forest = "Lf")[[p]]
    for (y in years[-1]) {
      nm <- sprintf("%s_%d", tg, y)
      set(s, j = nm, value = s[[p]] * as.integer(s$year == y))
      lev <- c(lev, nm)
    }
  }
  fe <- function(rhs) feols(
    as.formula(sprintf("log_yield ~ %s | city_id + year", paste(rhs, collapse = " + "))),
    s, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full"))

  # --- プール式（本番 R3）---
  mp <- fe(c("h", "D", "G", "F_", lev, ctrl))
  dp <- unname(coef(mp)["D"]); sp <- unname(se(mp)["D"])

  # --- 飽和式と年軸の恒等式分解 ---
  ms <- suppressMessages(fe(c(sprintf("i(year, %s)", c("D", "h", "G", "F_")),
                              lev, ctrl)))
  # D を他の全回帰子（FE 含む）に射影した残差
  Dt <- resid(feols(
    as.formula(sprintf("D ~ %s | city_id + year",
                       paste(c("h", "G", "F_", lev, ctrl), collapse = " + "))),
    s, fixef.rm = "none"))
  den <- sum(Dt^2)
  wy <- vapply(years, function(y) sum(Dt[s$year == y] * s$D[s$year == y]) / den, 0)
  names(wy) <- as.character(years)

  pv <- pick_idx(ms, "D", years)
  yr_D <- pv$yr
  dt <- unname(coef(ms)[pv$idx])
  wD <- wy[as.character(yr_D)]
  main <- sum(wD * dt)

  # 汚染項（年飽和の他スロープ）
  cont <- list()
  for (a in c("h", "G", "F_")) {
    pa <- pick_idx(ms, a, years)
    th <- unname(coef(ms)[pa$idx])
    Dta <- vapply(pa$yr, function(y)
      sum(Dt[s$year == y] * s[[a]][s$year == y]) / den, 0)
    cont[[a]] <- sum(Dta * th)
  }
  tot_cont <- sum(unlist(cont))
  rel <- (main + tot_cont) / dp - 1

  hw <- wald_equal(coef(ms)[pv$idx], vcov(ms)[pv$idx, pv$idx])
  i2010 <- match("2010", names(wD))

  list(
    sum = data.table(
      window = z$lab, ctrl = ctrl_mode, n = as.integer(nobs(mp)),
      n_city = uniqueN(s$city_id), n_yr_id = length(yr_D),
      delta_pool = dp, se_pool = sp, t_pool = dp / sp,
      sd_D = sd(s$D), effect_sd = dp * sd(s$D),
      omega_2010 = if (is.na(i2010)) NA_real_ else unname(wD[i2010]),
      delta_2010 = if (is.na(i2010)) NA_real_ else dt[i2010],
      share_2010 = if (is.na(i2010)) NA_real_ else
        100 * unname(wD[i2010]) * dt[i2010] / dp,
      main_pct = 100 * main / dp, cont_pct = 100 * tot_cont / dp,
      n_neg = sum(wD < 0), hhi = sum((abs(wD) / sum(abs(wD)))^2),
      top3_pct = 100 * sum(sort(abs(wD), decreasing = TRUE)[1:3]) / sum(abs(wD)),
      chi2 = hw[1], df = length(wD) - 1L, p_homo = hw[2], cond_RV = hw[3],
      rel_err = rel),
    byg = data.table(window = z$lab, ctrl = ctrl_mode, year = yr_D,
                     omega = unname(wD), delta_t = dt,
                     share = 100 * unname(wD) * dt / dp),
    cont = data.table(window = z$lab, ctrl = ctrl_mode,
                      source = c("水準 h", "coast", "forest"),
                      pct = 100 * unlist(cont) / dp))
}

# -----------------------------------------------------------------------------
# 全セルを回す
# -----------------------------------------------------------------------------
cat("\n==================== 窓 × コントロールの揃え方 ====================\n")
S <- list(); B <- list(); C <- list()
for (z in WINS) {
  for (cm in c("固定暦月", "窓ベース")) {
    if (cm == "窓ベース" && !z$ctrl_win) next
    r <- run_cell(z, cm)
    if (is.null(r)) next
    k <- paste(z$tag, cm)
    S[[k]] <- r$sum; B[[k]] <- r$byg; C[[k]] <- r$cont
  }
}
S <- rbindlist(S); B <- rbindlist(B); C <- rbindlist(C)

print(S[, .(window, ctrl, n, delta = round(delta_pool, 8), t = round(t_pool, 2),
            eff_sd = round(effect_sd, 6), w2010 = round(omega_2010, 4),
            d2010 = round(delta_2010, 6), sh2010 = round(share_2010, 1))],
      row.names = FALSE)
cat("\n")
print(S[, .(window, ctrl, main_pct = round(main_pct, 1),
            cont_pct = round(cont_pct, 1), n_neg, hhi = round(hhi, 4),
            top3 = round(top3_pct, 1), chi2 = round(chi2, 2),
            p = signif(p_homo, 3), rel_err = signif(rel_err, 2))],
      row.names = FALSE)
save_csv(S, "t16_summary"); save_csv(B, "t16_by_year"); save_csv(C, "t16_contamination")

# -----------------------------------------------------------------------------
# 検算1：恒等式がどのセルでも閉じるか
# -----------------------------------------------------------------------------
cat("\n==================== 検算1：恒等式 ====================\n")
cat(sprintf("相対残差の最大 = %.2e（%d セル）\n", max(abs(S$rel_err)), nrow(S)))
stopifnot(max(abs(S$rel_err)) < 1e-6)
cat("→ **どの窓・どのコントロールでも恒等式は閉じる。** 分解は窓の選択に依存しない。\n")
save_csv(S[, .(window, ctrl, rel_err)], "t16_identity")

# -----------------------------------------------------------------------------
# 検算2：本番セルが既存の公表値を再現するか
# -----------------------------------------------------------------------------
cat("\n==================== 検算2：本番セルの再現 ====================\n")
base <- S[window == "c. GDD ＋ 実測アンカー（本番）" & ctrl == "固定暦月"]
stopifnot(nrow(base) == 1)
cat(sprintf("プール delta = %+.11f（公表 +0.00158047567、差 %.2e）\n",
            base$delta_pool, base$delta_pool - 0.00158047567379567))
stopifnot(abs(base$delta_pool - 0.00158047567379567) < 1e-10)
cat(sprintf("omega_2010 = %.6f（T18 は 0.272658）、n = %d\n",
            base$omega_2010, base$n))
stopifnot(abs(base$omega_2010 - 0.272658) < 1e-5)
if (!is.na(T18)) {
  t18 <- fread(T18, encoding = "UTF-8")
  # t18_by_year.csv の列は spec, year, omega, delta, contrib, share。
  # 3段ぶん入っているので段3（本番 R3）に絞り、改名してから結合する。
  t18 <- t18[grepl("^3\\.", spec), .(year, omega_t18 = omega, delta_t18 = delta)]
  j <- merge(B[window == "c. GDD ＋ 実測アンカー（本番）" & ctrl == "固定暦月",
               .(year, omega, delta_t)], t18, by = "year")
  stopifnot(nrow(j) == 24)
  cat(sprintf("T18 との突合（24年）: omega の最大差 %.2e、delta の最大差 %.2e\n",
              max(abs(j$omega - j$omega_t18)), max(abs(j$delta_t - j$delta_t18))))
  stopifnot(max(abs(j$omega - j$omega_t18)) < 1e-10)
}
cat("→ 同じコードが本番の数値を再現する。窓の差はスペックの差でコードの差ではない。\n")

# -----------------------------------------------------------------------------
# 検算3：固定暦月の窓が本当に 7-8月 か
# -----------------------------------------------------------------------------
# 既存の `GSR_78`・`APCP_78` は7-8月の集計である。私が作った `fix_` 窓の
# コントロールがこれと一致すれば、**窓が厳密に 7/1-8/31 である**ことの証明になる。
# 一致する以上、固定暦月セルの「固定暦月コントロール」と「窓ベースコントロール」は
# **同一の回帰**になる。表に2行出るのは重複ではなく、この検算の帰結である。
cat("\n==================== 検算3：固定暦窓が 7-8月 か ====================\n")
for (p in c("GSR", "APCP")) {
  a <- s0[[paste0(p, "_78")]]; b <- s0[[paste0("fix_", p, "_rip")]]
  g <- is.finite(a) & is.finite(b)
  cat(sprintf("%-5s 既存の固定暦月 対 fix_ 窓: 最大差 %.3e（%d 行）\n",
              p, max(abs(a[g] - b[g])), sum(g)))
  stopifnot(max(abs(a[g] - b[g])) < 1e-9)
}
# 窓はタグで特定する（WINS は line 80 で絞られるので添字では当てにならない）
FIXLAB <- vapply(Filter(function(z) z$tag == "fix_", WINS),
                 function(z) z$lab, "")
stopifnot(length(FIXLAB) == 1)
fa <- S[window == FIXLAB]
if (nrow(fa) == 2) {
  cat(sprintf(paste0("→ 一致する。だから固定暦月セルの2行は同一の回帰である",
                     "（delta の差 %.2e、omega_2010 の差 %.2e）。\n"),
              diff(fa$delta_pool), diff(fa$omega_2010)))
  stopifnot(abs(diff(fa$delta_pool)) < 1e-12)
}

# -----------------------------------------------------------------------------
# 検算4：コントロールを窓に揃えると何が動くか（旧 T13）
# -----------------------------------------------------------------------------
cat("\n==================== 検算4：コントロールの揃え方（旧 T13）====================\n")
# 固定暦月の窓は上の検算3 でコントロールが同一と分かっているので外す
# （差がゼロの行を「動かなかった」と読ませてはいけない）。
cw <- dcast(S[window %in% S[ctrl == "窓ベース"]$window & window != FIXLAB],
            window ~ ctrl, value.var = c("delta_pool", "t_pool", "cont_pct", "n"))
setnames(cw, gsub("固定暦月", "fix", gsub("窓ベース", "win", names(cw))))
print(cw[, .(window, d_fix = round(delta_pool_fix, 8), d_win = round(delta_pool_win, 8),
             pct = round(100 * (delta_pool_win / delta_pool_fix - 1), 1),
             t_fix = round(t_pool_fix, 2), t_win = round(t_pool_win, 2),
             cont_fix = round(cont_pct_fix, 1), cont_win = round(cont_pct_win, 1))],
      row.names = FALSE)
save_csv(cw, "t16_controls")
cat(sprintf("\ndelta の変化幅: %+.1f%% 〜 %+.1f%%\n",
            min(100 * (cw$delta_pool_win / cw$delta_pool_fix - 1)),
            max(100 * (cw$delta_pool_win / cw$delta_pool_fix - 1))))

# 日射・降水の窓間相関（固定暦月 対 窓ベース）
cat("\nコントロールそのものの違い（本番標本）\n")
for (p in c("GSR", "APCP")) {
  a <- s0[[paste0(p, "_78")]]; b <- s0[[paste0("obs_", p, "_rip")]]
  cat(sprintf("  %-5s 固定暦月 平均 %8.3f / 窓ベース 平均 %8.3f、相関 %.4f\n",
              p, mean(a), mean(b), cor(a, b)))
}

# -----------------------------------------------------------------------------
# 検算5：標本をそろえても結論が変わらないか
# -----------------------------------------------------------------------------
# fix_ と clim_ は 4,588 行、他は 4,584 行である（obs_ の出穂日が 4 行欠ける）。
# **delta の差が窓由来か標本由来か**を分けるため、全窓を共通標本で回し直す。
cat("\n==================== 検算5：共通標本 ====================\n")
KEYS <- s0[, .(city_id, year)]
cat(sprintf("共通標本 = 本番と同じ %d 行\n", nrow(KEYS)))
SC <- rbindlist(lapply(WINS, function(z) {
  r <- run_cell(z, "固定暦月", keys = KEYS)
  if (is.null(r)) NULL else r$sum
}))
cmp <- merge(S[ctrl == "固定暦月", .(window, n_own = n, d_own = delta_pool,
                                     t_own = t_pool, w_own = omega_2010)],
             SC[, .(window, n_cmn = n, d_cmn = delta_pool, t_cmn = t_pool,
                    w_cmn = omega_2010)], by = "window")
cmp[, d_pct := 100 * (d_cmn / d_own - 1)]
print(cmp[, .(window, n_own, n_cmn, d_own = round(d_own, 8),
              d_cmn = round(d_cmn, 8), d_pct = round(d_pct, 2),
              t_own = round(t_own, 2), t_cmn = round(t_cmn, 2),
              w_own = round(w_own, 4), w_cmn = round(w_cmn, 4))],
      row.names = FALSE)
save_csv(SC, "t16_common_sample")
cat(sprintf("\n共通標本にしたときの delta の変化は最大 %.2f%%。\n",
            max(abs(cmp$d_pct))))
# 「標本の差ではない」と言えるのは、窓間の差（固定暦月は本番の 24%）に比べて
# 標本を揃えた変化が小さく、**かつ固定暦月については差が縮まらない**ときだけ。
# 無条件に書かず、その2つを確かめてから書く。
fixrow <- cmp[window == FIXLAB]
base_d <- cmp[window == "c. GDD ＋ 実測アンカー（本番）"]$d_cmn
gap_pct <- 100 * (1 - fixrow$d_cmn / base_d)
stopifnot(nrow(fixrow) == 1, fixrow$d_pct < 0)   # 固定暦月は縮まらず、むしろ下がる
if (max(abs(cmp$d_pct)) < 0.5 * gap_pct) {
  cat(sprintf(paste0("→ **窓ごとの差は標本の差では説明できない。** 固定暦月と本番の",
                     "開きは %.1f%% で、標本をそろえた変化（最大 %.2f%%）の",
                     " %.0f 倍である。\n"),
              gap_pct, max(abs(cmp$d_pct)), gap_pct / max(abs(cmp$d_pct))))
  cat(sprintf("  しかも固定暦月は共通標本で **%.2f%%** とさらに下がる。\n",
              fixrow$d_pct))
} else {
  cat("→ **注意: 標本をそろえた変化が窓間の差に比べて小さくない。**\n")
}
cat(sprintf("  （clim_ は共通標本で %.2f%% 動く。本番との開きの一部は標本由来である）\n",
            cmp[window == "e. 置き場所を平年に固定（T24）"]$d_pct))

# -----------------------------------------------------------------------------
# 本題：重みの集中はどの窓でも起きるか
# -----------------------------------------------------------------------------
cat("\n==================== 重みの集中 ====================\n")
print(S[, .(window, ctrl, w2010 = round(omega_2010, 4), hhi = round(hhi, 4),
            top3 = round(top3_pct, 1), n_neg, n_yr_id)], row.names = FALSE)
cat(sprintf("\nomega_2010 の範囲 %.4f 〜 %.4f、HHI の範囲 %.4f 〜 %.4f、"
            , min(S$omega_2010, na.rm = TRUE), max(S$omega_2010, na.rm = TRUE),
            min(S$hhi), max(S$hhi)))
cat(sprintf("負の重みは %d 〜 %d 年\n", min(S$n_neg), max(S$n_neg)))
cat(sprintf("同質性はどのセルでも棄却されるか: p の最大 = %.4g（%d セル中 %d セルで p<0.05）\n",
            max(S$p_homo), nrow(S), sum(S$p_homo < 0.05)))

# chi2 を段をまたいで読む前に、制約共分散 RVR' の条件数を見る（S4 の所見4・5 の教訓）。
# 危険域は 1e8（T36 §0）。これは設計行列の条件数とは別の量である。
cat("\n同質性検定の RVR' の条件数（chi2 の精度。危険域 1e8）\n")
print(S[order(-cond_RV), .(window, ctrl, chi2 = round(chi2, 2),
                           cond_RV = signif(cond_RV, 3))], row.names = FALSE)
stopifnot(max(S$cond_RV) < 1e8)
cat(sprintf("最大 %.2e（%s / %s）。最小 %.2e。倍率 %.1f 倍。\n",
            max(S$cond_RV), S[which.max(cond_RV)]$window,
            S[which.max(cond_RV)]$ctrl, min(S$cond_RV),
            max(S$cond_RV) / min(S$cond_RV)))
# 外れ値は gdd_ の**2セルとも**なので、最大を1つ除くだけでは群の比較にならない。
# 最大の半分より下を「他の群」とする。
oth <- S[cond_RV < 0.5 * max(cond_RV)]$cond_RV
hi <- S[cond_RV >= 0.5 * max(cond_RV)]
cat(sprintf("外れ値の群 (%d セル): %s\n", nrow(hi),
            paste(sprintf("%.2e", sort(hi$cond_RV)), collapse = ", ")))
cat(sprintf("他の群 (%d セル): %.2e 〜 %.2e\n",
            length(oth), min(oth), max(oth)))
cat(sprintf(paste0("→ どのセルも危険域には遠い。ただし最大のセルは他の %.0f〜%.0f 倍で、",
                   "\n  **その chi2 (%.2f) を引くときはこの外れ値を併記する**。\n"),
            max(S$cond_RV) / max(oth), max(S$cond_RV) / min(oth),
            S[which.max(cond_RV)]$chi2))

# 年別 omega の窓間相関
cat("\n年別 omega の窓間相関（固定暦月コントロール）\n")
bw <- dcast(B[ctrl == "固定暦月"], year ~ window, value.var = "omega")
mm <- as.matrix(bw[, -1])
cr <- cor(mm, use = "pairwise.complete.obs")
print(round(cr, 3))

sink(); close(con)
cat("出力: research/model/output/t16_*.csv\n")
