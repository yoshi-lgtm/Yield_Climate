# =============================================================================
# T26. A3（脱落修飾変数）の感度分析 —— Cinelli & Hazlett (2020)
# =============================================================================
#
# 問い（261004_goals_and_todo.md T26、261102_outline.md §3.5 A3）
# ---------------------------------------------------------------
#   delta をゼロにするには、脱落した修飾変数が `heat x consol30` と
#   対数収量にどれだけ強く相関していなければならないか。
#
# §3.5 の A1-A6 のうち **binding なのは A3 だけ**である。A3 を歪めるのは
# (i) 断面で consol30 と相関し、(ii) **それ自体が heat を修飾する**
# （h x W の形で入る）変数だけである。したがって感度分析の「交絡」Z は
# **脱落した修飾変数 h x W** であり、ベンチマークには**実際に入れている
# 修飾変数 `heat x coast`** を使える。これが本稿の設計の利点である。
#
# 出典（原典で確認済み。2026年11月28日）
# --------------------------------------
#   Cinelli, C., & Hazlett, C. (2020). "Making sense of sensitivity:
#   extending omitted variable bias."
#   Journal of the Royal Statistical Society, Series B (Statistical
#   Methodology). doi:10.1111/rssb.12348
#   （手元の版は著者版 PDF 41頁で "Forthcoming in ... 2020" と記載。
#     巻号頁は当該 PDF に無いので本稿では DOI で引く）
#
# 使う式（すべて原典から直接転記。番号は原典のもの）
# --------------------------------------------------
#   (13) |bias| = se(tau_res) * sqrt(R2_YZ|DX * R2_DZ|X / (1 - R2_DZ|X)) * sqrt(df)
#   (12) se(tau)  = se(tau_res) * sqrt((1-R2_YZ|DX)/(1-R2_DZ|X)) * sqrt(df/(df-1))
#   (14) 相対バイアス = BF / |f_YD|X|,  BF = |R_YZ|DX * f_DZ|X|,  f_YD|X = t/sqrt(df)
#   (18) RV_q = 0.5 * (sqrt(f_q^4 + 4 f_q^2) - f_q^2),  f_q = q * |f_YD|X|
#   (19) f_{q,alpha} = f_q - |t*_{alpha,df-1}|/sqrt(df-1)
#   (20) RV_{q,alpha} = 0.5 * (sqrt(f^4 + 4 f^2) - f^2) を f_{q,alpha} で
#        （f_{q,alpha} <= 0 なら 0）
#        R2_YD|X = t^2/(t^2+df)  … 「極端シナリオ」（R_YZ|DX = 1 のとき必要な R2_DZ|X）
#   (64) R2_DZ|X   = k_D * f2_DXj|X-j
#   (65) k_D <= 1 / f2_DXj|X-j
#   (84) R2_YZ|DX <= Lambda^2 * f2_YXj|X-j,D
#        Lambda  = (sqrt(k_Y) + f_KD * f_DXj|X-j) / sqrt(1 - f_KD^2 * f2_DXj|X-j)
#        f_KD    = sqrt(k_D) * R_DXj|X-j / sqrt(1 - k_D * R2_DXj|X-j)
#
# **重要な前提**：(9)-(13) は古典的（等分散）OLS の se と残差自由度で導かれて
# いる。本稿の見出し推論は市町村クラスターなので、**感度分析は iid の se・df
# で回し、クラスター t は参照用に併記する**。クラスター頑健な拡張は原典の
# 範囲外である（§4 の限界に書く）。
#
# 実行は**リポジトリルート**から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t26_ovb_sensitivity.R
# =============================================================================

suppressPackageStartupMessages({
  library(fixest); library(data.table)
})
setFixest_notes(FALSE)

pk <- function(x) x[file.exists(x)][1]
PANEL <- pk(c("research/model/kanto_panel_2000_2023.csv",
              "Yield_Climate/research/model/kanto_panel_2000_2023.csv"))
CD <- pk(c("results/city_coastdist.csv", "Yield_Climate/results/city_coastdist.csv"))
FR <- pk(c("results/city_forest.csv",    "Yield_Climate/results/city_forest.csv"))
stopifnot(!is.na(PANEL), !is.na(CD), !is.na(FR))
OUT <- file.path(dirname(PANEL), "output")
stopifnot(dir.exists(OUT))

CTRL <- c("GSR_78", "APCP_78")
HEAT <- "obs_HD35"
ALPHA <- 0.05

sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }
num <- function(x, k = 6) formatC(x, format = "f", digits = k)
pc  <- function(x) sprintf("%.1f%%", 100 * x)

# =============================================================================
# 0. Cinelli & Hazlett (2020) の式を実装する
# =============================================================================
rv_q <- function(t, df, q = 1) {
  f <- q * abs(t) / sqrt(df)
  0.5 * (sqrt(f^4 + 4 * f^2) - f^2)
}
rv_q_alpha <- function(t, df, q = 1, alpha = 0.05) {
  fq <- q * abs(t) / sqrt(df)
  fa <- abs(qt(alpha / 2, df - 1)) / sqrt(df - 1)
  f  <- fq - fa
  if (f <= 0) return(0)
  rv <- 0.5 * (sqrt(f^4 + 4 * f^2) - f^2)
  # 原典 脚注13: まれに RV_{q,alpha} <= 1 - 1/fq^2 のとき下の式に差し替える
  if (rv <= 1 - 1 / fq^2) rv <- (fq^2 - fa^2) / (1 + fq^2)
  rv
}
r2_yd_x <- function(t, df) t^2 / (t^2 + df)          # 極端シナリオ
f2 <- function(r2) r2 / (1 - r2)                      # Cohen's f^2

# (13) 与えられた (R2_DZ|X, R2_YZ|DX) でのバイアスの絶対値と調整後の推定値
adj <- function(est, se, df, r2d, r2y) {
  bias <- se * sqrt(r2y * r2d / (1 - r2d)) * sqrt(df)
  se2  <- se * sqrt((1 - r2y) / (1 - r2d)) * sqrt(df / (df - 1))
  e2   <- sign(est) * (abs(est) - bias)
  list(bias = bias, est = e2, se = se2, t = e2 / se2)
}

# (64)(84) ベンチマーク共変量 Xj の k 倍の強さの交絡の上限
bound_kk <- function(r2_d_xj, r2_y_xj, kD, kY) {
  f2d <- f2(r2_d_xj)
  stopifnot(kD <= 1 / f2d)                           # (65)
  r2d <- kD * f2d
  rdx <- sqrt(r2_d_xj)
  f_kd <- sqrt(kD) * rdx / sqrt(1 - kD * r2_d_xj)
  fd   <- rdx / sqrt(1 - r2_d_xj)
  lam  <- (sqrt(kY) + f_kd * fd) / sqrt(1 - f_kd^2 * fd^2)
  r2y  <- min(lam^2 * f2(r2_y_xj), 1)
  list(r2d = r2d, r2y = r2y, lambda = lam)
}

# --- 実装の検算：原典 Table 1（Darfur の走例）を再現する -------------------
cat(strrep("=", 78), "\n0. 実装の検算（原典 Table 1 の走例を再現する）\n",
    strrep("=", 78), "\n", sep = "")
chk <- data.table(
  量 = c("R2_YD|X", "RV", "RV_{alpha=0.05}"),
  原典 = c("2.2%", "13.9%", "7.6%"),
  本実装 = c(pc(r2_yd_x(4.18, 783)), pc(rv_q(4.18, 783)), pc(rv_q_alpha(4.18, 783))))
print(chk, row.names = FALSE)
stopifnot(abs(r2_yd_x(4.18, 783) - 0.022) < 5e-4,
          abs(rv_q(4.18, 783) - 0.139) < 5e-4,
          abs(rv_q_alpha(4.18, 783) - 0.076) < 5e-4)
cat("→ 3値とも原典の表示桁で一致した。\n")

# =============================================================================
# 1. 標本と本番 R3（T20・T21・T24・T25 と同一の作り方）
# =============================================================================
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CD, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d <- merge(d, fread(FR, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")
cs <- unique(d[, .(city_id, coast, forest)])
for (v in c("coast", "forest")) {
  mu <- mean(cs[[v]]); sg <- sd(cs[[v]]); set(d, j = v, value = (d[[v]] - mu) / sg)
}

vv <- c("log_yield", HEAT, "consol30", "coast", "forest", CTRL, "city_id", "year")
s <- d[complete.cases(d[, ..vv])]
s[, D := get(HEAT) * consol30]
for (v in c("coast", "forest")) set(s, j = paste0("h_", v), value = s[[HEAT]] * s[[v]])
s[, gkey := as.character(year)]
keys <- sort(unique(s$gkey)); K <- length(keys)

slopes  <- c(HEAT, "h_coast", "h_forest")
levvars <- c("consol30", "coast", "forest")
lv <- character(0)
for (v in levvars) for (k in keys[-1]) {
  n <- sprintf("L%s_%s", v, k); set(s, j = n, value = s[[v]] * as.integer(s$gkey == k))
  lv <- c(lv, n)
}
rp <- c("D", slopes, lv, CTRL)
rs <- c("i(gkey, D)", sprintf("i(gkey, %s)", slopes), lv, CTRL)
ff <- function(r) as.formula(sprintf("log_yield ~ %s | city_id + year",
                                     paste(r, collapse = " + ")))

# 感度分析は iid（古典的 OLS）で回す。クラスターは参照用に別途取る。
fit <- function(r, vc) feols(ff(r), s, vcov = vc, fixef.rm = "none",
                             ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE)
mp_i <- fit(rp, "iid");      mp_c <- fit(rp, ~city_id)
ms_i <- fit(rs, "iid");      ms_c <- fit(rs, ~city_id)
DF <- degrees_freedom(mp_i, type = "resid")
cat(sprintf("\n標本 %d行 / %d市町村 / %d年。プール式の残差自由度 df = %d\n",
            nrow(s), uniqueN(s$city_id), K, DF))

# =============================================================================
# 2. 主項・omega（T21 と同一手順。SE は iid の VCV から二次形式で取る）
# =============================================================================
gx <- function(m, v) {
  p <- strsplit(names(coef(m)), ":", fixed = TRUE)
  i <- which(vapply(p, function(z) length(z) >= 4 && z[1] == "gkey" && z[4] == v, logical(1)))
  i[order(vapply(p[i], function(z) z[3], character(1)))]
}
idD <- gx(ms_i, "D"); stopifnot(length(idD) == K)
M  <- as.data.frame(demean(s[, ..rp], s[, .(city_id, year)], tol = 1e-10, iter = 10000))
Dt <- as.numeric(residuals(lm(
        as.formula(paste("D ~", paste(c(slopes, lv, CTRL), collapse = " + "), "- 1")),
        data = M)))
ssq <- sum(Dt^2); set(s, j = "Dtil", value = Dt)
wD <- s[, .(w = sum(Dtil * D) / ssq), by = gkey][order(gkey)]$w
cf <- coef(ms_i)
main <- sum(wD * cf[idD])
qse <- function(V, id, w) { a <- numeric(nrow(V)); a[id] <- w; sqrt(drop(t(a) %*% V %*% a)) }
main_se_i <- qse(vcov(ms_i), idD, wD)
main_se_c <- qse(vcov(ms_c), idD, wD)
i2010 <- which(keys == "2010"); stopifnot(length(i2010) == 1)

# =============================================================================
# 3. 最小限の報告（原典 Table 1 の形式）
# =============================================================================
cat("\n", strrep("=", 78), "\n3. 最小限の報告（原典 Table 1 の形式）\n",
    strrep("=", 78), "\n", sep = "")

targets <- list(
  list(nm = "delta_pool（プール係数）",
       est = unname(coef(mp_i)["D"]), se = unname(se(mp_i)["D"]),
       t_c = unname(coef(mp_c)["D"] / se(mp_c)["D"]), kind = "単一係数"),
  list(nm = "delta_2010（寄与 87.2% の年）",
       est = unname(cf[idD][i2010]), se = unname(se(ms_i)[idD][i2010]),
       t_c = unname(coef(ms_c)[idD][i2010] / se(ms_c)[idD][i2010]), kind = "単一係数"),
  list(nm = "主項 sum_t w_t delta_t",
       est = main, se = main_se_i, t_c = main / main_se_c, kind = "線形結合"))

tab <- rbindlist(lapply(targets, function(x) {
  t_i <- x$est / x$se
  data.table(対象 = x$nm, 種別 = x$kind, 推定値 = x$est,
             SE_iid = x$se, t_iid = t_i, t_cluster = x$t_c,
             R2_YD_X = r2_yd_x(t_i, DF),
             RV = rv_q(t_i, DF), RV_alpha = rv_q_alpha(t_i, DF, alpha = ALPHA),
             df = DF)
}))
print(tab[, .(対象, 種別, 推定値 = num(推定値), SE_iid = num(SE_iid, 7),
              t_iid = round(t_iid, 2), t_cluster = round(t_cluster, 2),
              `R2_YD|X` = pc(R2_YD_X), RV = pc(RV),
              `RV_a=.05` = pc(RV_alpha))], row.names = FALSE)
cat(sprintf("df = %d。**感度分析は iid で回す**（原典の (9)-(13) は古典的 OLS の se・df で導かれている）。\n", DF))
cat("クラスター t は参照用。クラスター頑健な拡張は原典の範囲外である。\n")

# =============================================================================
# 4. ベンチマーク —— 実際に入れている修飾変数と比べる
# =============================================================================
cat("\n", strrep("=", 78), "\n4. ベンチマーク（Xj の k 倍の強さの脱落修飾）\n",
    strrep("=", 78), "\n", sep = "")

# Xj の部分 R2 を取る。R2_D~Xj|X-j と R2_Y~Xj|X-j,D。
# いずれも「Xj を落としたときの残差分散の増え方」なので、t 値から取れる:
#   R2 = t^2 / (t^2 + df)
part_r2 <- function(m, v, df) {
  tt <- unname(coef(m)[v] / se(m)[v]); tt^2 / (tt^2 + df)
}
# R2_Y~Xj|X-j,D は結果式（D を含む）の Xj の t から
r2_y_xj <- vapply(slopes, function(v) part_r2(mp_i, v, DF), numeric(1))
# R2_D~Xj|X-j は D を Xj と残りに回した式の Xj の t から（FE 込み）
r2_d_xj <- vapply(slopes, function(v) {
  oth <- c(setdiff(slopes, v), lv, CTRL)
  m <- feols(as.formula(sprintf("D ~ %s | city_id + year", paste(c(v, oth), collapse = " + "))),
             s, vcov = "iid", fixef.rm = "none", ssc = ssc(K.fixef = "full"),
             warn = FALSE, notes = FALSE)
  part_r2(m, v, degrees_freedom(m, type = "resid"))
}, numeric(1))

bm <- data.table(Xj = slopes, R2_D_Xj = r2_d_xj, R2_Y_Xj = r2_y_xj)
bm[, `k_Dの上限(65)` := 1 / f2(R2_D_Xj)]
bm[, 用途 := ifelse(Xj == HEAT, "参照のみ（修飾変数ではない）", "ベンチマーク")]
cat("\n=== ベンチマーク共変量の部分 R2 ===\n")
print(bm[, .(Xj, `R2_D~Xj|X-j` = pc(R2_D_Xj), `R2_Y~Xj|X-j,D` = pc(R2_Y_Xj),
             `k_Dの上限(65)` = round(`k_Dの上限(65)`, 1), 用途)], row.names = FALSE)
cat("\n【heat 主効果をベンチマークに使わない理由】\n")
cat("  A3 の交絡 Z は**脱落した修飾変数 h x W** である。heat 主効果はレベルであって\n")
cat("  修飾ではなく、しかも D = heat x consol30 と機械的に強く共線（R2 46.9%）なので、\n")
cat("  これを基準にすると「heat 自身の何倍か」という別の問いになり、k の上限も 1.1 に\n")
cat("  潰れる。**ベンチマークは実際に入れている修飾変数 h_coast・h_forest に限る。**\n")

# --- 検算：Xj を落としたときの実際の変化が (13) と一致するか -----------------
cat("\n=== 検算：Xj を本当に落として (13) と比べる ===\n")
cat("(13) の se(tau_res)・df は**Z を入れていない制限モデル**のものなので、\n")
cat("Xj を落とした式の se・df を入れる（ここを本番式のもので代用すると合わない）。\n")
dpool_i <- unname(coef(mp_i)["D"]); sepool_i <- unname(se(mp_i)["D"])
vchk <- rbindlist(lapply(slopes, function(v) {
  m0 <- fit(setdiff(rp, v), "iid")              # Xj を落とした＝制限モデル
  res <- unname(coef(m0)["D"]); se_res <- unname(se(m0)["D"])
  df_res <- degrees_freedom(m0, type = "resid")
  pred <- adj(res, se_res, df_res, bm[Xj == v, R2_D_Xj], bm[Xj == v, R2_Y_Xj])
  data.table(Xj = v, 制限値 = res, 本番値 = dpool_i,
             実際の_bias = res - dpool_i, `(13)の|bias|` = pred$bias,
             相対誤差 = abs(abs(res - dpool_i) - pred$bias) / abs(res - dpool_i))
}))
print(vchk[, .(Xj, 制限値 = num(制限値), 実際の_bias = num(実際の_bias, 7),
               `(13)の|bias|` = num(`(13)の|bias|`, 7),
               相対誤差 = formatC(相対誤差, format = "e", digits = 1))], row.names = FALSE)
stopifnot(all(vchk$相対誤差 < 1e-8))
cat("→ (13) は Xj 自身の部分 R2 を入れると**実際の脱落バイアスと厳密に一致する**\n")
cat("  （相対誤差 1e-8 未満）。式と部分 R2 の計算がどちらも正しいことの検算になる。\n")

# --- k 倍の強さの脱落修飾が delta_pool をどこへ動かすか ---------------------
cat("\n=== `heat x coast` の k 倍の強さの脱落修飾（k_D = k_Y = k）===\n")
r2d_c <- bm[Xj == "h_coast", R2_D_Xj]; r2y_c <- bm[Xj == "h_coast", R2_Y_Xj]
kmax <- 1 / f2(r2d_c)
ks <- c(0.25, 0.5, 1, 2, 3)
ks <- ks[ks <= kmax]
kt <- rbindlist(lapply(ks, function(k) {
  b <- bound_kk(r2d_c, r2y_c, k, k)
  a <- adj(dpool_i, sepool_i, DF, b$r2d, b$r2y)
  data.table(k = k, R2_DZ_X = b$r2d, R2_YZ_DX = b$r2y, Lambda = b$lambda,
             調整後delta = a$est, 調整後SE = a$se, 調整後t = a$t,
             除去率 = 1 - a$est / dpool_i)
}))
print(kt[, .(k, `R2_DZ|X` = pc(R2_DZ_X), `R2_YZ|DX` = pc(R2_YZ_DX),
             Lambda = round(Lambda, 3), 調整後delta = num(調整後delta),
             調整後t = round(調整後t, 2), 除去率 = pc(除去率))], row.names = FALSE)

# --- delta_pool をゼロにするのに必要な k ------------------------------------
need_k <- function(est, se, df, r2d_xj, r2y_xj, target = 0) {
  g <- function(k) {
    b <- bound_kk(r2d_xj, r2y_xj, k, k)
    adj(est, se, df, b$r2d, b$r2y)$est - target
  }
  hi <- 1 / f2(r2d_xj) * (1 - 1e-9)
  if (g(1e-6) < 0) return(NA_real_)
  if (g(hi) > 0) return(Inf)
  uniroot(g, c(1e-6, hi), tol = 1e-10)$root
}
cat("\n=== delta_pool を消す／有意でなくするのに必要な k（coast 基準）===\n")
t_crit <- abs(qt(ALPHA / 2, DF - 1))
k0 <- need_k(dpool_i, sepool_i, DF, r2d_c, r2y_c, 0)
ksig <- (function() {
  g <- function(k) { b <- bound_kk(r2d_c, r2y_c, k, k)
                     a <- adj(dpool_i, sepool_i, DF, b$r2d, b$r2y); abs(a$t) - t_crit }
  hi <- 1 / f2(r2d_c) * (1 - 1e-9)
  if (g(1e-6) < 0) return(0)
  if (g(hi) > 0) return(Inf)
  uniroot(g, c(1e-6, hi), tol = 1e-10)$root
})()
cat(sprintf("  k_Dの上限(65) = %.1f（これ以上強い直交交絡はデータが排除する）\n", kmax))
cat(sprintf("  delta_pool をゼロにする k            = %s\n",
            if (is.na(k0)) "（k->0 でも既にゼロ）" else if (is.infinite(k0))
              sprintf("上限 %.1f でも消えない", kmax) else sprintf("%.2f", k0)))
cat(sprintf("  delta_pool を 5%%水準で有意でなくする k = %s\n",
            if (ksig == 0) "0（iid でも既に非有意）" else if (is.infinite(ksig))
              sprintf("上限 %.1f でも非有意にならない", kmax) else sprintf("%.2f", ksig)))

# --- 3本すべてと同じ強さ（グループ版）---------------------------------------
cat("\n=== 修飾2本（coast・forest）をまとめてベンチマークにする ===\n")
MODS <- c("h_coast", "h_forest")
rss <- function(m) sum(residuals(m)^2)
dfm <- function(f, r) feols(as.formula(sprintf(f, paste(r, collapse = " + "))), s,
                            vcov = "iid", fixef.rm = "none", ssc = ssc(K.fixef = "full"),
                            warn = FALSE, notes = FALSE)
# R2_D~X(group)|X-group : D を group 抜きに回した残差から
d_no <- dfm("D ~ %s | city_id + year", setdiff(rp, c("D", MODS)))
d_all <- dfm("D ~ %s | city_id + year", setdiff(rp, "D"))
r2d_grp <- 1 - rss(d_all) / rss(d_no)
# R2_Y~X(group)|X-group,D : 結果式から group を落とした残差から（D は残す）
mp_nomod <- fit(setdiff(rp, MODS), "iid")
r2y_grp <- 1 - rss(mp_i) / rss(mp_nomod)
cat(sprintf("  R2_D~X(2本)|X-  = %s、R2_Y~X(2本)|X-,D = %s、k_Dの上限 = %.1f\n",
            pc(r2d_grp), pc(r2y_grp), 1 / f2(r2d_grp)))
k0g <- need_k(dpool_i, sepool_i, DF, r2d_grp, r2y_grp, 0)
cat(sprintf("  delta_pool をゼロにする k（修飾2本基準） = %s\n",
            if (is.infinite(k0g)) "上限でも消えない" else sprintf("%.2f", k0g)))

# --- 3つの対象すべてについて、必要な k をまとめる -----------------------------
cat("\n=== 3つの対象について、必要な k（coast 基準と 修飾2本基準）===\n")
r2d_f <- bm[Xj == "h_forest", R2_D_Xj]; r2y_f <- bm[Xj == "h_forest", R2_Y_Xj]
kk <- rbindlist(lapply(targets, function(x) {
  data.table(対象 = x$nm, 推定値 = x$est, t_iid = x$est / x$se,
             RV = rv_q(x$est / x$se, DF), R2_YD_X = r2_yd_x(x$est / x$se, DF),
             k_coast  = need_k(x$est, x$se, DF, r2d_c,   r2y_c,   0),
             k_forest = need_k(x$est, x$se, DF, r2d_f,   r2y_f,   0),
             k_mods   = need_k(x$est, x$se, DF, r2d_grp, r2y_grp, 0))
}))
print(kk[, .(対象, 推定値 = num(推定値), t_iid = round(t_iid, 2), RV = pc(RV),
             `coastの何倍` = round(k_coast, 2),
             `forestの何倍` = round(k_forest, 2),
             `修飾2本の何倍` = round(k_mods, 2))], row.names = FALSE)
cat("→ 等強度（k_D = k_Y）で見ると、**単独の修飾変数1本の 2.2-2.7倍**の強さが必要。\n")
cat("  ただし**修飾2本をまとめた強さなら 0.97倍**、つまり**『入れた地理的修飾2本と\n")
cat("  同じだけ効く脱落修飾が1つあれば delta_pool は消える』**。\n")

# --- 極端シナリオ：R2_YD|X と ベンチマークの R2_D~Xj|X-j を比べる -------------
cat("\n=== 極端シナリオ（原典 Table 1 の右下と同じ読み方）===\n")
ex <- rbindlist(lapply(targets, function(x) {
  tt <- x$est / x$se
  data.table(対象 = x$nm, 必要なR2_DZ_X = r2_yd_x(tt, DF))
}))
ex[, coastで足りるか  := ifelse(必要なR2_DZ_X < r2d_c, "足りる", "足りない")]
ex[, forestで足りるか := ifelse(必要なR2_DZ_X < r2d_f, "足りる", "足りない")]
print(ex[, .(対象, `必要なR2_DZ|X` = pc(必要なR2_DZ_X),
             `coast(1.8%)で足りるか` = coastで足りるか,
             `forest(7.3%)で足りるか` = forestで足りるか)], row.names = FALSE)
cat("読み方：脱落修飾が**対数収量の残差分散を100%説明する**という最悪の場合、\n")
cat("`heat x consol30` の残差分散のこれだけを説明すれば推定値はゼロになる。\n")
cat("**この閾値は実際に入れている修飾2本のどちらより小さい。**\n")
cat("→ 等強度では coast より強い交絡が必要だが、最悪の場合には coast 並みの\n")
cat("  処置側の相関だけで消える。**両方を併記するのが原典の報告形式である。**\n")
sv(ex, "t26_extreme_scenario")

# --- クラスター推論との関係を明示する ---------------------------------------
cat("\n=== クラスター推論との関係（ここを誤読させない）===\n")
tc <- unname(coef(mp_c)["D"] / se(mp_c)["D"])
cat(sprintf("  本稿の見出し推論は市町村クラスターで、delta_pool の t = %.2f。\n", tc))
cat(sprintf("  5%%の臨界値は %.2f なので、**クラスターでは既に有意でない**。\n", t_crit))
cat("  したがって『有意性がどれだけ頑健か』は本稿では問いにならない。\n")
cat("  問いは**点推定がどれだけ頑健か**であり、RV と上の k がそれに答える。\n")
cat("  上の RV_alpha は iid 検定についての値なので、本文では使わない。\n")
cat("\n  【参考・原典の範囲外】クラスター t をそのまま (18) に入れると:\n")
for (x in targets) cat(sprintf("    %s : t %.2f -> RV %s（iid の RV %s より小さい）\n",
                               x$nm, x$t_c, pc(rv_q(x$t_c, DF)),
                               pc(rv_q(x$est / x$se, DF))))
cat("  これは**導出の仮定を外れた代入**なので本文の数値には使わない。\n")
cat("  ただし向きは一方的で、**クラスターを考えると頑健性はさらに下がる**。\n")

sv(tab, "t26_minimal_reporting")
sv(bm, "t26_benchmark_r2")
sv(kt, "t26_bound_ladder")
sv(vchk, "t26_identity_check")
sv(kk, "t26_needed_k")
sv(data.table(量 = c("k_zero_coast", "k_sig_coast", "k_max_coast", "k_zero_mods",
                     "k_max_mods", "r2d_coast", "r2y_coast", "r2d_forest",
                     "r2y_forest", "r2d_mods", "r2y_mods",
                     "df", "t_crit", "t_cluster_pool"),
              値 = c(k0, ksig, kmax, k0g, 1 / f2(r2d_grp), r2d_c, r2y_c, r2d_f,
                     r2y_f, r2d_grp, r2y_grp, DF, t_crit, tc)),
   "t26_scalars")

cat("\n完了。\n")
