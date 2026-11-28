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
# 修飾変数 `heat x coast`・`heat x forest`** を使える。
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
#   (20) RV_{q,alpha} = 同じ形に f_{q,alpha} を入れる（<= 0 なら 0。脚注13 の例外も実装）
#        R2_YD|X = t^2/(t^2+df)  … 「極端シナリオ」（R_YZ|DX = 1 のとき必要な R2_DZ|X）
#   (64) R2_DZ|X   = k_D * f2_DXj|X-j            (65) k_D <= 1 / f2_DXj|X-j
#   (69) グループ版も同形（部分 R2 をグループのものに置き換える）
#   (84) R2_YZ|DX <= Lambda^2 * f2_YXj|X-j,D
#        Lambda  = (sqrt(k_Y) + f_KD * f_DXj|X-j) / sqrt(1 - f_KD^2 * f2_DXj|X-j)
#        f_KD    = sqrt(k_D) * R_DXj|X-j / sqrt(1 - k_D * R2_DXj|X-j)
#
# **重要な前提1：iid で回す。**
#   (9)-(13) は古典的（等分散）OLS の se と残差自由度で導かれている。本稿の
#   見出し推論は市町村クラスターなので、感度分析は iid の se・df で回し、
#   クラスター t は参照用に併記する。クラスター頑健な拡張は原典の範囲外。
#
# **重要な前提2：対象ごとに「その対象自身のスペック」で df とベンチマークを取る。**
#   （2026年11月28日の /code-review 指摘1・2。初版はプール式の df と部分 R2 を
#     飽和式の対象にも流用していた。）
#   - delta_pool は**プール式**の係数。df はプール式のもの、ベンチマークは
#     h_coast・h_forest の各1列
#   - delta_2010 と主項は**飽和式**の量。df は飽和式のもの、ベンチマークは
#     i(gkey, h_coast) の**24列グループ**（脱落修飾も年飽和で入るので、
#     比較相手も年飽和の群でなければ同じものを比べていない）
#   - 主項は線形結合なので、FWL で「主項を担う1列」u を作って当てる（§1.5）。
#     u = Dtil %*% solve(G, w) が a'delta_hat = u'Y を満たす（検算あり）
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

CTRL  <- c("GSR_78", "APCP_78")
HEAT  <- "obs_HD35"
ALPHA <- 0.05

sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }
num <- function(x, k = 6) formatC(x, format = "f", digits = k)
pc  <- function(x, k = 1) sprintf(paste0("%.", k, "f%%"), 100 * x)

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
  if (rv <= 1 - 1 / fq^2) rv <- (fq^2 - fa^2) / (1 + fq^2)   # 原典 脚注13
  rv
}
r2_yd_x <- function(t, df) t^2 / (t^2 + df)          # 極端シナリオ
f2 <- function(r2) r2 / (1 - r2)                      # Cohen's f^2

# (13)(12) 与えられた (R2_DZ|X, R2_YZ|DX) でのバイアスと調整後の推定値
#   符号の約束：原典と同じ「推定値を小さくする向き」（sensemakr の reduce=TRUE）
adj <- function(est, se, df, r2d, r2y) {
  bias <- se * sqrt(r2y * r2d / (1 - r2d)) * sqrt(df)
  se2  <- se * sqrt((1 - r2y) / (1 - r2d)) * sqrt(df / (df - 1))
  e2   <- sign(est) * (abs(est) - bias)
  list(bias = bias, est = e2, se = se2, t = e2 / se2)
}

# (64)(69)(84) ベンチマーク Xj（単一列でも群でも同形）の k 倍の強さの交絡の上限
bound_kk <- function(r2_d_xj, r2_y_xj, kD, kY) {
  f2d <- f2(r2_d_xj)
  stopifnot(kD <= 1 / f2d)                           # (65)
  rdx  <- sqrt(r2_d_xj)
  f_kd <- sqrt(kD) * rdx / sqrt(1 - kD * r2_d_xj)
  fd   <- rdx / sqrt(1 - r2_d_xj)
  lam  <- (sqrt(kY) + f_kd * fd) / sqrt(1 - f_kd^2 * fd^2)
  list(r2d = kD * f2d, r2y = min(lam^2 * f2(r2_y_xj), 1), lambda = lam)
}

# |est| を frac 倍だけ減らすのに必要な k（k_D = k_Y = k）。**符号に依存しない。**
need_k <- function(est, se, df, r2d_xj, r2y_xj, frac = 1) {
  tgt <- frac * abs(est)
  g <- function(k) { b <- bound_kk(r2d_xj, r2y_xj, k, k)
                     adj(est, se, df, b$r2d, b$r2y)$bias - tgt }
  hi <- 1 / f2(r2d_xj) * (1 - 1e-9)
  if (g(hi) < 0)   return(Inf)                       # 上限でも足りない
  if (g(1e-9) > 0) return(0)                         # k->0 でも既に足りる
  uniroot(g, c(1e-9, hi), tol = 1e-12)$root
}
# |t| を臨界値まで落とすのに必要な k
need_k_sig <- function(est, se, df, r2d_xj, r2y_xj, tc) {
  g <- function(k) { b <- bound_kk(r2d_xj, r2y_xj, k, k)
                     abs(adj(est, se, df, b$r2d, b$r2y)$t) - tc }
  hi <- 1 / f2(r2d_xj) * (1 - 1e-9)
  if (g(1e-9) < 0) return(0)
  if (g(hi)   > 0) return(Inf)
  uniroot(g, c(1e-9, hi), tol = 1e-12)$root
}

# --- 実装の検算：原典 Table 1（Darfur の走例）を再現する -------------------
cat(strrep("=", 78), "\n0. 実装の検算（原典 Table 1 の走例を再現する）\n",
    strrep("=", 78), "\n", sep = "")
print(data.table(
  量   = c("R2_YD|X", "RV", "RV_{alpha=0.05}"),
  原典 = c("2.2%", "13.9%", "7.6%"),
  本実装 = c(pc(r2_yd_x(4.18, 783)), pc(rv_q(4.18, 783)), pc(rv_q_alpha(4.18, 783)))),
  row.names = FALSE)
stopifnot(abs(r2_yd_x(4.18, 783)    - 0.022) < 5e-4,
          abs(rv_q(4.18, 783)       - 0.139) < 5e-4,
          abs(rv_q_alpha(4.18, 783) - 0.076) < 5e-4)
cat("→ 3値とも原典の表示桁で一致した（sensemakr はこの環境に無い）。\n")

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
s  <- d[complete.cases(d[, ..vv])]
s[, D := get(HEAT) * consol30]
for (v in c("coast", "forest")) set(s, j = paste0("h_", v), value = s[[HEAT]] * s[[v]])
s[, gkey := as.character(year)]
keys <- sort(unique(s$gkey)); K <- length(keys)

slopes  <- c(HEAT, "h_coast", "h_forest")
MODS    <- c("h_coast", "h_forest")        # 修飾変数（ベンチマークに使えるもの）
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
fit <- function(r, vc) feols(ff(r), s, vcov = vc, fixef.rm = "none",
                             ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE)
mp_i <- fit(rp, "iid"); mp_c <- fit(rp, ~city_id)
ms_i <- fit(rs, "iid"); ms_c <- fit(rs, ~city_id)

N    <- nrow(s)
K_FE <- uniqueN(s$city_id) + uniqueN(s$year) - 1
DF_P <- N - length(rp) - K_FE                              # プール式の残差自由度
DF_S <- N - (4 * K + length(lv) + length(CTRL)) - K_FE      # 飽和式の残差自由度
stopifnot(DF_P == degrees_freedom(mp_i, type = "resid"),
          DF_S == degrees_freedom(ms_i, type = "resid"))
cat(sprintf("\n標本 %d行 / %d市町村 / %d年。残差自由度：プール式 %d、飽和式 %d\n",
            N, uniqueN(s$city_id), K, DF_P, DF_S))
cat("（**対象ごとに自分のスペックの df を使う。** 2026年11月28日の指摘2）\n")

# =============================================================================
# 2. FE を除去した設計行列。以降の部分 R2 はすべてここで計算する
# =============================================================================
# **年飽和した列は生の空間で作ってから非中心化する。** 1[t] * demean(D) は
# demean(1[t] * D) ではないので、順序を逆にすると FWL が成り立たない
# （2026年11月28日。初版はここを逆にしていて delta_2010 の t が 5.32 と出た）。
satnm <- function(v) paste0("S_", v, "_", keys)
for (v in c("D", slopes)) for (j in seq_len(K))
  set(s, j = paste0("S_", v, "_", keys[j]),
      value = s[[v]] * as.integer(s$gkey == keys[j]))
allv <- unique(c("log_yield", "D", slopes, unlist(lapply(c("D", slopes), satnm)), lv, CTRL))
MM <- as.matrix(demean(s[, ..allv], s[, .(city_id, year)], tol = 1e-10, iter = 10000))
Y  <- MM[, "log_yield"]
SD <- MM[, satnm("D"), drop = FALSE];     SH <- MM[, satnm(HEAT),      drop = FALSE]
SC <- MM[, satnm("h_coast"), drop = FALSE]; SF <- MM[, satnm("h_forest"), drop = FALSE]
BASE <- MM[, c(lv, CTRL), drop = FALSE]       # 水準項とコントロール（両スペック共通）

rss <- function(y, X) if (is.null(X) || ncol(X) == 0) sum(y^2) else sum(qr.resid(qr(X), y)^2)
pr2 <- function(y, Xoth, B) 1 - rss(y, cbind(Xoth, B)) / rss(y, Xoth)  # B の部分 R2
coefse <- function(y, Tc, Xoth, df) {        # T の係数・se（古典的 OLS。df は手で渡す）
  X <- cbind(Tc, Xoth); q <- qr(X)
  s2 <- sum(qr.resid(q, y)^2) / df
  c(est = unname(qr.coef(q, y)[1]), se = sqrt(s2 * chol2inv(qr.R(q))[1, 1]))
}

# --- 主項を担う1列 u を作る（§1.5。FWL） ------------------------------------
Dt_mat <- qr.resid(qr(cbind(SH, SC, SF, BASE)), SD)   # 飽和の D 列を非デルタ列に直交化
G  <- crossprod(Dt_mat)
# omega は T21 と同一手順。**分子の D は生の D である**（飽和式の回帰子が
# 1[t] * D_raw なので、恒等式の導出に入るのは生の D）。非中心化した D を使うと
# 合計は 1 のままなのに年ごとの配分が変わる —— 見逃しやすい（2026年11月28日）。
Dt1 <- qr.resid(qr(cbind(MM[, slopes, drop = FALSE], BASE)), MM[, "D"])
wD  <- vapply(keys, function(k) sum(Dt1[s$gkey == k] * s$D[s$gkey == k]), 0) / sum(Dt1^2)
stopifnot(abs(sum(wD) - 1) < 1e-9)
u   <- drop(Dt_mat %*% solve(G, wD))
# 「他のデルタ方向」= {sum_t c_t D_t : w'c = 0} の基底（ピボットの取り方に依らない空間）
piv <- which.max(abs(wD))
Wj  <- SD[, -piv, drop = FALSE] - outer(SD[, piv], wD[-piv] / wD[piv])
stopifnot(ncol(Wj) == K - 1)

# =============================================================================
# 3. 3つの対象を、それぞれ自分のスペックで組み立てる
# =============================================================================
i2010 <- which(keys == "2010"); stopifnot(length(i2010) == 1)
TG <- list(
  pool = list(nm = "delta_pool（プール係数）", kind = "単一係数（プール式）",
              Tc = MM[, "D"], oth = cbind(MM[, HEAT, drop = FALSE], BASE), df = DF_P,
              bmk = list(h_coast  = MM[, "h_coast",  drop = FALSE],
                         h_forest = MM[, "h_forest", drop = FALSE])),
  y2010 = list(nm = "delta_2010（寄与 87.2% の年）", kind = "単一係数（飽和式）",
               Tc = SD[, i2010],
               oth = cbind(SD[, -i2010, drop = FALSE], SH, BASE), df = DF_S,
               bmk = list(h_coast = SC, h_forest = SF)),
  # 主項は**ベンチマークを持たない**。線形結合には「処置変数」が一意に対応せず
  # （残差化方向は一意だがピボットの取り方で生の列が変わる）、原典の感度パラメータ
  # R2_D~Z|X が定義できない。RV と R2_YD|X は t と df だけで決まるので出せる。
  main = list(nm = "主項 sum_t w_t delta_t", kind = "線形結合（飽和式。§1.5）",
              Tc = u, oth = cbind(Wj, SH, SC, SF, BASE), df = DF_S,
              bmk = list()))

gx <- function(m, v) {
  p <- strsplit(names(coef(m)), ":", fixed = TRUE)
  i <- which(vapply(p, function(z) length(z) >= 4 && z[1] == "gkey" && z[4] == v, logical(1)))
  i[order(vapply(p[i], function(z) z[3], character(1)))]
}
idD <- gx(ms_i, "D"); stopifnot(length(idD) == K)
qse <- function(V, id, w) { a <- numeric(nrow(V)); a[id] <- w
                            sqrt(drop(t(a) %*% V %*% a)) }
main_pt <- sum(wD * coef(ms_i)[idD])
EST <- list(pool  = c(unname(coef(mp_i)["D"]),        unname(se(mp_i)["D"])),
            y2010 = c(unname(coef(ms_i)[idD][i2010]), unname(se(ms_i)[idD][i2010])),
            main  = c(main_pt,                        qse(vcov(ms_i), idD, wD)))
TCL <- c(pool  = unname(coef(mp_c)["D"] / se(mp_c)["D"]),
         y2010 = unname(coef(ms_c)[idD][i2010] / se(ms_c)[idD][i2010]),
         main  = main_pt / qse(vcov(ms_c), idD, wD))

# --- 検算：手で組んだ設計行列が fixest の当てはめを再現するか ----------------
cat("\n", strrep("=", 78), "\n3.0 検算：手で組んだ設計行列が fixest を再現するか\n",
    strrep("=", 78), "\n", sep = "")
VF <- rbindlist(lapply(names(TG), function(k) {
  x <- TG[[k]]
  cs_ <- coefse(Y, x$Tc, if (length(x$bmk)) cbind(x$oth, do.call(cbind, x$bmk))
                          else x$oth, x$df)
  e <- EST[[k]]
  # 主項の列 u は尺度が a'G^-1a 倍ずれるので **t 値で**比べる（部分 R2 は尺度不変）
  data.table(対象 = x$nm, 手組み_t = cs_[["est"]] / cs_[["se"]], fixest_t = e[1] / e[2],
             相対誤差 = abs(cs_[["est"]] / cs_[["se"]] - e[1] / e[2]) / abs(e[1] / e[2]))
}))
print(VF[, .(対象, 手組み_t = round(手組み_t, 6), fixest_t = round(fixest_t, 6),
             相対誤差 = formatC(相対誤差, format = "e", digits = 1))], row.names = FALSE)
stopifnot(all(VF$相対誤差 < 1e-8))
cat("→ 3対象とも fixest の t と一致した。**主項の列 u は FWL で正しく作れている。**\n")
cat(sprintf("  さらに u'Y = %.9f、主項 = %.9f（相対誤差 %.1e）\n",
            sum(u * Y), main_pt, abs(sum(u * Y) - main_pt) / abs(main_pt)))
stopifnot(abs(sum(u * Y) - main_pt) / abs(main_pt) < 1e-8)

# =============================================================================
# 3.1 最小限の報告（原典 Table 1 の形式）
# =============================================================================
cat("\n", strrep("=", 78), "\n3.1 最小限の報告（原典 Table 1 の形式）\n",
    strrep("=", 78), "\n", sep = "")
tab <- rbindlist(lapply(names(TG), function(k) {
  x <- TG[[k]]; e <- EST[[k]]; ti <- e[1] / e[2]
  data.table(対象 = x$nm, 種別 = x$kind, 推定値 = e[1], SE_iid = e[2],
             t_iid = ti, t_cluster = TCL[[k]], df = x$df,
             R2_YD_X = r2_yd_x(ti, x$df), RV = rv_q(ti, x$df),
             RV_alpha = rv_q_alpha(ti, x$df, alpha = ALPHA))
}))
print(tab[, .(対象, 推定値 = num(推定値), SE_iid = num(SE_iid, 7),
              t_iid = round(t_iid, 2), t_cl = round(t_cluster, 2), df,
              `R2_YD|X` = pc(R2_YD_X, 2), RV = pc(RV), RV_a = pc(RV_alpha))],
      row.names = FALSE)
cat("**感度分析は iid で回す**（原典の (9)-(13) は古典的 OLS の se・df で導かれている）。\n")
cat("**df は対象ごとに違う**（プール式と飽和式でパラメータ数が違う）。\n")

# =============================================================================
# 3.2 ベンチマーク —— 対象ごとに、その対象自身のスペックで取る
# =============================================================================
cat("\n", strrep("=", 78), "\n3.2 ベンチマーク共変量の部分 R2（対象ごと）\n",
    strrep("=", 78), "\n", sep = "")
bmk_sets <- function(x) if (!length(x$bmk)) list() else
  c(x$bmk, list(`修飾2本` = do.call(cbind, x$bmk)))
oth_minus <- function(x, B) {          # 他の修飾列（ベンチマークに入れない分）
  fb <- do.call(cbind, x$bmk)
  fb[, setdiff(colnames(fb), colnames(B)), drop = FALSE]
}
HASB <- vapply(TG, function(x) length(x$bmk) > 0, logical(1))
BM <- rbindlist(lapply(names(TG)[HASB], function(k) {
  x <- TG[[k]]; cands <- bmk_sets(x)
  rbindlist(lapply(names(cands), function(bn) {
    B <- cands[[bn]]; rest <- oth_minus(x, B)
    r2d <- pr2(x$Tc, cbind(x$oth, rest), B)
    r2y <- pr2(Y, cbind(x$Tc, x$oth, rest), B)
    data.table(対象 = x$nm, Xj = bn, 列数 = ncol(B), R2_D_Xj = r2d, R2_Y_Xj = r2y,
               kD_max = 1 / f2(r2d))
  }))
}))
print(BM[, .(対象, Xj, 列数, `R2_D~Xj|X-j` = pc(R2_D_Xj, 2),
             `R2_Y~Xj|X-j,D` = pc(R2_Y_Xj, 2), `kDの上限(65)` = round(kD_max, 1))],
      row.names = FALSE)
cat("\n**飽和式の対象ではベンチマークも年飽和の24列群である**（脱落修飾も年飽和で\n")
cat("入るので、比較相手も群でなければ同じものを比べていない。2026年11月28日の指摘1）。\n")
cat("群版の境界は原典 式(66)-(69) で、単一列版と同形である。\n")

# heat 主効果：参照のみ（修飾変数ではない）
r2d_h  <- pr2(MM[, "D"], cbind(MM[, MODS, drop = FALSE], BASE), MM[, HEAT, drop = FALSE])
mp_noh <- fit(setdiff(rp, HEAT), "iid")
cat(sprintf("\n【参照】heat 主効果（プール式）：R2_D~Xj|X-j = %s、kD の上限 %.1f。\n",
            pc(r2d_h, 1), 1 / f2(r2d_h)))
cat("  **ベンチマークに使わない。** A3 の Z は脱落した**修飾変数**だが heat 主効果は\n")
cat("  水準であり、しかも D = heat x consol30 と機械的に強く共線なので上限が潰れる。\n")
cat(sprintf("  （ただし落とすと delta_pool は %s -> **%s** と符号が反転する。\n",
            num(EST$pool[1]), num(coef(mp_noh)["D"])))
cat("    これは A3 ではなく**水準項の定式化への感度**なので §8.3 に別項で開示する。）\n")

# =============================================================================
# 3.3 検算：Xj を本当に落として式 (13) と比べる
# =============================================================================
cat("\n", strrep("=", 78), "\n3.3 検算：Xj を本当に落として式 (13) と比べる\n",
    strrep("=", 78), "\n", sep = "")
cat("(13) の se(tau_res)・df は**Z を入れていない制限モデル**のものである。\n")
VC <- rbindlist(lapply(names(TG)[HASB], function(k) {
  x <- TG[[k]]; cands <- bmk_sets(x)
  rbindlist(lapply(names(cands), function(bn) {
    B <- cands[[bn]]; oth_r <- cbind(x$oth, oth_minus(x, B))
    df_r <- x$df + ncol(B)                              # 制限モデルの df
    cr <- coefse(Y, x$Tc, oth_r, df_r)                  # 制限（Z なし）
    cf <- coefse(Y, x$Tc, cbind(oth_r, B), x$df)        # 本番（Z あり）
    b  <- BM[対象 == x$nm & Xj == bn]
    pr <- adj(cr[["est"]], cr[["se"]], df_r, b$R2_D_Xj, b$R2_Y_Xj)
    act <- cr[["est"]] - cf[["est"]]
    data.table(対象 = x$nm, Xj = bn, 列数 = ncol(B), 実際の_bias = act,
               式13の_bias = pr$bias,
               相対誤差 = abs(abs(act) - pr$bias) / abs(act),
               余裕 = pr$bias / abs(act))
  }))
}))
print(VC[, .(対象, Xj, 列数, 実際の_bias = formatC(実際の_bias, format = "e", digits = 3),
             式13の_bias = formatC(式13の_bias, format = "e", digits = 3),
             相対誤差 = formatC(相対誤差, format = "e", digits = 1),
             余裕倍 = round(余裕, 2))], row.names = FALSE)
# **単一列のベンチマークでは (13) は等式**、**群では上界**である（原典 §4.5：
# 複数交絡では Z*gamma という1本に潰れるので、群の部分 R2 を入れた (13) は
# 上界を与える）。したがって検算も分ける。
stopifnot(all(VC[列数 == 1, 相対誤差] < 1e-7))     # 等式
stopifnot(all(VC[列数 >  1, 余裕] >= 1 - 1e-9))     # 上界
cat("\n→ **単一列のベンチマークでは (13) は等式**（相対誤差 1e-14）。\n")
cat("  **群のベンチマークでは (13) は上界**であり、実際にすべて上から押さえている\n")
cat(sprintf("  （余裕 %.2f-%.2f倍）。原典 §4.5 のとおりで、これは仕様である。\n",
            min(VC[列数 > 1, 余裕]), max(VC[列数 > 1, 余裕])))
cat("  したがって**群を基準にした k は「最悪の場合これだけで足りる」の意味**になる。\n")

# =============================================================================
# 3.4 梯子：`heat x coast` の k 倍（delta_pool）
# =============================================================================
cat("\n", strrep("=", 78), "\n3.4 梯子：`heat x coast` の k 倍（delta_pool。k_D = k_Y = k）\n",
    strrep("=", 78), "\n", sep = "")
bc <- BM[対象 == TG$pool$nm & Xj == "h_coast"]; ep <- EST$pool
ks <- c(0.25, 0.5, 1, 2, 3); ks <- ks[ks <= bc$kD_max]
LAD <- rbindlist(lapply(ks, function(k) {
  b <- bound_kk(bc$R2_D_Xj, bc$R2_Y_Xj, k, k)
  a <- adj(ep[1], ep[2], DF_P, b$r2d, b$r2y)
  data.table(k = k, R2_DZ_X = b$r2d, R2_YZ_DX = b$r2y, Lambda = b$lambda,
             調整後delta = a$est, 調整後t = a$t, 除去率 = 1 - a$est / ep[1])
}))
print(LAD[, .(k, `R2_DZ|X` = pc(R2_DZ_X, 2), `R2_YZ|DX` = pc(R2_YZ_DX, 2),
              Lambda = round(Lambda, 3), 調整後delta = num(調整後delta),
              調整後t = round(調整後t, 2), 除去率 = pc(除去率))], row.names = FALSE)

# =============================================================================
# 3.5 ゼロにするのに必要な k（対象 × ベンチマーク）
# =============================================================================
cat("\n", strrep("=", 78), "\n3.5 ゼロにするのに必要な k（対象 x ベンチマーク）\n",
    strrep("=", 78), "\n", sep = "")
t_crit <- abs(qt(ALPHA / 2, DF_P - 1))
KK <- rbindlist(lapply(names(TG)[HASB], function(k) {
  x <- TG[[k]]; e <- EST[[k]]
  r <- data.table(対象 = x$nm, 推定値 = e[1], t_iid = e[1] / e[2], df = x$df,
                  RV = rv_q(e[1] / e[2], x$df))
  for (bn in names(bmk_sets(x))) {
    b <- BM[対象 == x$nm & Xj == bn]
    r[[paste0("k_", bn)]] <- need_k(e[1], e[2], x$df, b$R2_D_Xj, b$R2_Y_Xj)
  }
  r
}))
print(KK[, .(対象, 推定値 = num(推定値), t_iid = round(t_iid, 2), df, RV = pc(RV),
             coastの何倍 = round(k_h_coast, 2), forestの何倍 = round(k_h_forest, 2),
             修飾2本の何倍 = round(`k_修飾2本`, 2))], row.names = FALSE)
kp <- KK[対象 == TG$pool$nm]
cat(sprintf("\n→ 等強度（k_D = k_Y）では、delta_pool を消すのに修飾1本の **%.2f-%.2f倍**、\n",
            min(kp$k_h_coast, kp$k_h_forest), max(kp$k_h_coast, kp$k_h_forest)))
cat(sprintf("  **修飾2本をまとめた強さなら %.2f倍**が必要。\n", kp$`k_修飾2本`))
cat("\n**主項はこの表に出せない。** 線形結合には処置変数が一意に対応しないので、\n")
cat("原典の感度パラメータ R2_D~Z|X が定義できず、ベンチマーク比較ができない。\n")
cat(sprintf("主項について書けるのは**ベンチマークに依らない量だけ**：RV %s と\n",
            pc(rv_q(EST$main[1] / EST$main[2], DF_S))))
cat(sprintf("極端シナリオの閾値 %s（§3.6）。これらは t と df だけで決まる。\n",
            pc(r2_yd_x(EST$main[1] / EST$main[2], DF_S), 2)))
ks_p <- need_k_sig(ep[1], ep[2], DF_P, bc$R2_D_Xj, bc$R2_Y_Xj, t_crit)
cat(sprintf("  iid 検定で 5%%非有意にする k（coast 基準）：%s\n",
            if (is.infinite(ks_p)) sprintf("上限 %.1f でも非有意にならない", bc$kD_max)
            else sprintf("%.2f", ks_p)))

# =============================================================================
# 3.6 極端シナリオ（原典 Table 1 の右下と同じ読み方）
# =============================================================================
cat("\n", strrep("=", 78), "\n3.6 極端シナリオ\n", strrep("=", 78), "\n", sep = "")
cat("脱落修飾が対数収量の残差分散を**100%**説明する最悪の場合、処置側の残差分散を\n")
cat("どれだけ説明すれば推定値がゼロになるか。答えは R2_YD|X である。\n")
cat("比較相手は**式(64) の k=1 の値 f2(R2_D~Xj|X-j)** に揃える（生の R2 ではない）。\n")
EX <- rbindlist(lapply(names(TG)[HASB], function(k) {
  x <- TG[[k]]; e <- EST[[k]]; need <- r2_yd_x(e[1] / e[2], x$df)
  r <- data.table(対象 = x$nm, 必要なR2_DZ_X = need)
  for (bn in names(bmk_sets(x))) {
    b <- BM[対象 == x$nm & Xj == bn]; k1 <- f2(b$R2_D_Xj)
    r[[paste0("k1_", bn)]] <- k1
    r[[paste0("足りるか_", bn)]] <- if (need < k1) "足りる" else "足りない"
  }
  r
}))
print(EX[, .(対象, `必要なR2_DZ|X` = pc(必要なR2_DZ_X, 2),
             `coast(k=1)` = pc(k1_h_coast, 2), coastで足りるか = 足りるか_h_coast,
             `forest(k=1)` = pc(k1_h_forest, 2), forestで足りるか = 足りるか_h_forest)],
      row.names = FALSE)
cat(sprintf("（主項の閾値は %s だが、比較相手が定義できないので判定を出さない。）\n",
            pc(r2_yd_x(EST$main[1] / EST$main[2], DF_S), 2)))
if (all(EX$足りるか_h_coast == "足りる") && all(EX$足りるか_h_forest == "足りる")) {
  cat("→ **閾値は実際に入れている修飾2本のどちらより小さい。** 等強度では修飾1本より\n")
  cat("  強い交絡が必要なのに、最悪の場合には修飾1本並みの処置側の相関だけで消える。\n")
  cat("  **2つの読みは逆を向く。両方を併記するのが原典の報告形式である。**\n")
} else {
  cat("→ 閾値がベンチマークを上回る対象がある。表のとおりに読むこと。\n")
}

# =============================================================================
# 4. クラスター推論との関係
# =============================================================================
cat("\n", strrep("=", 78), "\n4. クラスター推論との関係（ここを誤読させない）\n",
    strrep("=", 78), "\n", sep = "")
tc_p <- TCL[["pool"]]
cat(sprintf("  本稿の見出し推論は市町村クラスターで、delta_pool の t = %.2f。\n", tc_p))
cat(sprintf("  5%%の臨界値は %.2f なので、クラスターでは **%s**。\n", t_crit,
            if (abs(tc_p) < t_crit) "既に有意でない" else "まだ有意である"))
if (abs(tc_p) < t_crit) {
  cat("  したがって『有意性がどれだけ頑健か』は本稿では問いにならない。\n")
  cat("  問いは**点推定がどれだけ頑健か**であり、RV と上の k がそれに答える。\n")
  cat("  上の RV_alpha は iid 検定についての値なので、本文では使わない。\n")
}
cat("\n  【参考・原典の範囲外】クラスター t をそのまま (18) に入れると:\n")
CL <- rbindlist(lapply(names(TG), function(k) {
  x <- TG[[k]]; e <- EST[[k]]
  data.table(対象 = x$nm, t_cluster = TCL[[k]], RV_cluster = rv_q(TCL[[k]], x$df),
             RV_iid = rv_q(e[1] / e[2], x$df))
}))
CL[, 向き := ifelse(RV_cluster < RV_iid, "下がる", "上がる")]
print(CL[, .(対象, t_cl = round(t_cluster, 2), RV_cluster = pc(RV_cluster),
             RV_iid = pc(RV_iid), 向き)], row.names = FALSE)
cat("  これは**導出の仮定を外れた代入**なので本文の数値には使わない。\n")
if (all(CL$向き == "下がる"))
  cat("  ただし**向きは3対象とも一方的である：クラスターを考えると頑健性は下がる。**\n")

sv(tab, "t26_minimal_reporting")
sv(BM,  "t26_benchmark_r2")
sv(LAD, "t26_bound_ladder")
sv(EX,  "t26_extreme_scenario")
sv(KK,  "t26_needed_k")
sv(VC,  "t26_identity_check")
sv(CL,  "t26_cluster_reference")
sv(data.table(量 = c("N", "G", "K", "df_pool", "df_sat", "t_crit", "t_cluster_pool",
                     "k_sig_coast_pool", "r2d_heat_main", "delta_pool_no_heat"),
              値 = c(N, uniqueN(s$city_id), K, DF_P, DF_S, t_crit, tc_p, ks_p,
                     r2d_h, unname(coef(mp_noh)["D"]))),
   "t26_scalars")

cat("\n完了。\n")
