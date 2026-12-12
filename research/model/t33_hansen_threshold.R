# =============================================================================
# T33: 用量方向の閾値回帰（Hansen 1999 の枠組みを借りる）
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t33_hansen_threshold.R
#
# 出力 : research/model/output/t33_{grid,test,slopes,boot,balance,sensitivity}.csv
#        と t33_log.txt
#
# -----------------------------------------------------------------------------
# 何を出すか／出さないか（`261206_threshold_distribution_policy.md` §0.2）
#
#   閾値効果の有無の検定（F ＋ 個体ブロック・ブートストラップ）  出す
#   gamma の点推定（グリッドは q の相異値）                      出す
#   regime 別スロープの区間（クラスター頑健）                    出す
#   **gamma の LR 信頼区間（Theorem 1）**                        **出さない**
#
# LR 区間を出さない理由は手抜きではない。原典の Assumption 7（q は連続分布で
# 閾値に正の密度）・Assumption 8（q_it = gamma を排除）に抵触し、さらに
# クラスター下では臨界値が別になる（原典 §6 が認めつつ値を与えていない）。
#
# **「Hansen (1999) を適用した」と書いてはいけない。** 均衡核・連続化・
# クラスター頑健を積むと原典の定理は使えない。借りているのは**検定統計量と
# Davies 問題の扱いだけ**である（方針文書 §6 の禁止事項）。
#
# 検定を chi^2 と書かないこと。F = (S0 - S(gamma_hat)) / sigma^2 ＋
# ブートストラップ p 値で、帰無は beta_1 = beta_2 である。
# （chi^2 で「h 線形」を棄却したのは T22・T27 で、別の検定である）
#
# -----------------------------------------------------------------------------
# 設計（左辺を見る前に決めた）
#
#   閾値変数 q    obs_HDD35（S3 で作った連続な曝露。正の 2,343 値がすべて一意）
#   regime     q <= gamma / q > gamma  ** 用量方向に切る。年方向には切らない **
#   gamma の範囲  **ゼロより上**（ゼロの点質量 36.2% は度日版でも消えない）
#   標本        均衡核（原典が自分で均衡部分標本を取っている。脚注1）
#   切り替える項  h と D = h*c の2本（**事前に決めた**。V2 で coast/forest も切る版）
#
# 切り替えない項：h*coast・h*forest、年 × 水準の交差項（Lc・Lk・Lf 各23本）、
# GSR_78・APCP_78。これらは撹乱項であって閾値の対象ではない。
# =============================================================================

suppressMessages({
  library(fixest)
  library(data.table)
})

pick <- function(c0) { h <- c0[file.exists(c0)]; if (length(h)) h[1] else NA }
PANEL <- pick(c("research/model/kanto_panel_2000_2023.csv",
                "Yield_Climate/research/model/kanto_panel_2000_2023.csv"))
CDIST <- pick(c("results/city_coastdist.csv", "Yield_Climate/results/city_coastdist.csv"))
FRST  <- pick(c("results/city_forest.csv", "Yield_Climate/results/city_forest.csv"))
OUT_DIR <- "research/model/output"
stopifnot(!is.na(PANEL), !is.na(CDIST), !is.na(FRST))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

con <- file(file.path(OUT_DIR, "t33_log.txt"), open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)
sv <- function(x, nm) fwrite(x, file.path(OUT_DIR, paste0(nm, ".csv")), bom = TRUE)

set.seed(20261212L)           # ブートストラップの再現性
B_BOOT  <- 300L               # 原典の応用と同じ回数
N_GRID  <- 100L               # gamma の格子点数（観測統計量とブートストラップで**同一**）
TRIM_HI <- 0.10               # 高 regime に最低 10% の観測を残す（感度で 0.05 も）
CTRL <- c("GSR_78", "APCP_78")

# -----------------------------------------------------------------------------
# データ
# -----------------------------------------------------------------------------
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CDIST, encoding = "UTF-8")[, .(city_id, coast = coast_km)],
           by = "city_id")
d <- merge(d, fread(FRST, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)],
           by = "city_id")
V <- c("log_yield", "obs_HD35", "obs_HDD35", "consol30", "coast", "forest",
       CTRL, "city_id", "year")
s <- d[complete.cases(d[, ..V])]
years <- sort(unique(s$year))
NY <- length(years)

cs <- unique(s[, .(city_id, coast, forest)])
for (x in c("coast", "forest")) {
  mu <- mean(cs[[x]]); sg <- sd(cs[[x]])
  set(s, j = x, value = (s[[x]] - mu) / sg)
}
s[, n_city := .N, by = city_id]
setorder(s, city_id, year)   # ブロック・ブートストラップが時点の対応を要求する

cat("==================== 標本 ====================\n")
cat(sprintf("分析標本: %d 行 / %d 市町村 / %d 年\n",
            nrow(s), uniqueN(s$city_id), NY))

# --- 検算1：均衡核の数え方（方針文書 §0.3 は 155市町村・3,720行と書いている）---
raw <- copy(d); raw[, nc := .N, by = city_id]
bal_raw <- uniqueN(raw[nc == NY]$city_id)
bal <- s[n_city == NY]
cat(sprintf("\n検算1 均衡核の数え方\n"))
cat(sprintf("  ① 欠測を問わない生パネル基準  : %d 市町村 / %d 行\n",
            bal_raw, bal_raw * NY))
cat(sprintf("  ② 推定標本（曝露が非欠測）基準: %d 市町村 / %d 行  ← **こちらを使う**\n",
            uniqueN(bal$city_id), nrow(bal)))
lost <- setdiff(unique(raw[nc == NY]$city_id), unique(bal$city_id))
cat(sprintf("  ①で均衡だが②で外れる: %d 件（%s）—— obs_HD35 の欠測\n",
            length(lost), paste(lost, collapse = ", ")))
cat(sprintf("  → **方針文書 §0.3 の「155市町村・3,720行」は①の数である。**\n"))
cat(sprintf("     推定では G = %d である。検定の自由度・クラスター数はこちらを使う。\n",
            uniqueN(bal$city_id)))
balance <- data.table(
  basis = c("① 欠測を問わない生パネル", "② 推定標本（曝露が非欠測）"),
  n_city_balanced = c(bal_raw, uniqueN(bal$city_id)),
  n_rows = c(bal_raw * NY, nrow(bal)),
  dropped_city = c("", paste(lost, collapse = ";")))
sv(balance, "t33_balance")

# 高曝露の保持率（方針文書は HD35>=11 で 350 -> 326 = 93.1% と書いている）
for (thr in c(11L, 8L)) {
  a <- sum(s$obs_HD35 >= thr); b <- sum(bal$obs_HD35 >= thr)
  cat(sprintf("  HD35 >= %2d の観測: 全標本 %d -> 均衡核 %d（保持率 %.1f%%）\n",
              thr, a, b, 100 * b / a))
}

# -----------------------------------------------------------------------------
# 設計行列を作る
# -----------------------------------------------------------------------------
# `hv` が regime で切り替わる曝露、`q` が閾値変数。
build <- function(dat, hv) {
  z <- copy(dat)
  z[, h := get(hv)]
  z[, q := obs_HDD35]
  z[, G_ := h * coast][, F_ := h * forest]
  lev <- character(0)
  for (p in c("consol30", "coast", "forest")) {
    tg <- c(consol30 = "Lc", coast = "Lk", forest = "Lf")[[p]]
    for (y in years[-1]) {
      nm <- sprintf("%s_%d", tg, y)
      set(z, j = nm, value = z[[p]] * as.integer(z$year == y))
      lev <- c(lev, nm)
    }
  }
  list(dat = z, lev = lev)
}

# -----------------------------------------------------------------------------
# 速い経路：FE を一度だけ落とし、gamma 依存の列だけ毎回落とす
# -----------------------------------------------------------------------------
# FWL より、y と全回帰子を FE で射影してから OLS すれば係数と SSR は一致する。
# gamma に依らない列は**一度だけ**落とせる。gamma 依存の4列は格子ごとに落とすが、
# ブートストラップでは x も q も固定なので**格子ごとに一度**落とせば足りる。
ssr_of <- function(ydm, Xg, Xfix) {
  X <- cbind(Xg, Xfix)
  fit <- .lm.fit(X, ydm)
  sum(fit$residuals^2)
}

# -----------------------------------------------------------------------------
# 1スペック分の推定
# -----------------------------------------------------------------------------
run_spec <- function(dat, hv, switch_cf, lab, trim_hi = TRIM_HI, n_grid = N_GRID,
                     boot = TRUE, wild = FALSE) {
  bd <- build(dat, hv)
  z <- bd$dat; lev <- bd$lev
  fe <- z[, .(city_id, year)]

  # gamma の格子：**正の q の上**に取り、高 regime に最低 trim_hi を残す
  qq <- z$q
  hi_cut <- as.numeric(quantile(qq, 1 - trim_hi))
  pos <- sort(unique(qq[qq > 0]))
  cand <- pos[pos <= hi_cut]
  stopifnot(length(cand) >= 2)
  # 相異値は多すぎるので分位格子にそろえる（**観測統計量もブートストラップも同一格子**）
  grid <- if (length(cand) <= n_grid) cand else
    unique(as.numeric(quantile(cand, seq(0, 1, length.out = n_grid))))

  # 切り替えない列
  fixcols <- c("G_", "F_", lev, CTRL)
  if (switch_cf) fixcols <- c(lev, CTRL)     # V2 は coast/forest も切り替える
  Xfix <- as.matrix(demean(z[, ..fixcols], fe))
  Xfix <- Xfix[, apply(Xfix, 2, function(v) sd(v) > 1e-12), drop = FALSE]
  ydm  <- as.numeric(demean(z[, .(log_yield)], fe)[[1]])

  # 帰無（単一 regime）の SSR
  null_sw <- if (switch_cf) c("h", "D", "G_", "F_") else c("h", "D")
  z[, D := h * consol30]
  X0 <- as.matrix(demean(z[, ..null_sw], fe))
  S0 <- ssr_of(ydm, X0, Xfix)
  K0 <- ncol(X0) + ncol(Xfix) + uniqueN(z$city_id) + NY - 1L

  # gamma 依存の列を格子ごとに作って落とす（一度だけ。ブートストラップで再利用）
  Xg_list <- vector("list", length(grid))
  for (g in seq_along(grid)) {
    gv <- grid[g]
    lo <- as.numeric(z$q <= gv)
    cols <- data.table(h1 = z$h * lo, h2 = z$h * (1 - lo),
                       D1 = z$h * lo * z$consol30,
                       D2 = z$h * (1 - lo) * z$consol30)
    if (switch_cf) {
      cols[, `:=`(G1 = z$h * lo * z$coast, G2 = z$h * (1 - lo) * z$coast,
                  F1 = z$h * lo * z$forest, F2 = z$h * (1 - lo) * z$forest)]
    }
    Xg_list[[g]] <- as.matrix(demean(cols, fe))
  }

  # 観測統計量
  Sg <- vapply(Xg_list, function(Xg) ssr_of(ydm, Xg, Xfix), 0)
  gi <- which.min(Sg)
  g_hat <- grid[gi]
  Smin <- Sg[gi]
  K1 <- ncol(Xg_list[[gi]]) + ncol(Xfix) + uniqueN(z$city_id) + NY - 1L
  sig2 <- Smin / (nrow(z) - K1)
  Fstat <- (S0 - Smin) / sig2

  cat(sprintf("\n---------- %s ----------\n", lab))
  # 格子は**厳密に正**でなければならない（ゼロの点質量 36.2% は度日版でも
  # 消えないので、gamma をゼロ以下に取ると regime が退化する）。桁を出して
  # 目で確認できるようにし、同時に機械で守る。
  stopifnot(min(grid) > 0)
  cat(sprintf("標本 %d 行 / %d 市町村、格子 %d 点（q の正値 %.6f 〜 %.6f、"
              , nrow(z), uniqueN(z$city_id), length(grid), min(grid), max(grid)))
  cat(sprintf("高 regime の最低割合 %.0f%%）\n", 100 * trim_hi))
  pct_zero <- 100 * mean(z$q == 0)
  pct_lo_pos <- 100 * mean(z$q > 0 & z$q <= g_hat)
  cat(sprintf("gamma_hat = %.4f（低 regime %.1f%% = ゼロ %.1f%% ＋ 正で閾値以下 %.1f%%、"
              , g_hat, 100 * mean(z$q <= g_hat), pct_zero, pct_lo_pos))
  cat(sprintf("高 regime %.1f%%）\n", 100 * mean(z$q > g_hat)))
  cat(sprintf("  **低 regime のスロープ h1 を識別しているのは「正で閾値以下」の %.1f%% だけ**\n",
              pct_lo_pos))
  cat("  （q = 0 の行は h = 0 なので h1 に何も寄与しない）\n")
  cat(sprintf("S0 = %.6f、S(gamma_hat) = %.6f、sigma^2 = %.3e、**F = %.3f**\n",
              S0, Smin, sig2, Fstat))
  # sigma^2 の分母は N - K（FE も数える）とした。原典は n(T-1) を使う。
  # **p 値は同じ規約で作ったブートストラップ分布と比べるので、規約の違いは
  # p 値に効かない**（観測統計量と F* の両方に同じ定数が掛かる）。
  cat(sprintf("  （sigma^2 の分母 = N - K = %d。原典の n(T-1) = %d なら F = %.3f。\n",
              nrow(z) - K1, uniqueN(z$city_id) * (NY - 1L),
              (S0 - Smin) / (Smin / (uniqueN(z$city_id) * (NY - 1L)))))
  cat("   p 値はどちらの規約でも同じ —— 観測統計量と F* に同じ定数が掛かるだけである）\n")

  # regime 別スロープ（クラスター頑健）。ここは feols で出す
  lo <- as.numeric(z$q <= g_hat)
  z[, `:=`(h1 = h * lo, h2 = h * (1 - lo),
           D1 = h * lo * consol30, D2 = h * (1 - lo) * consol30)]
  sw <- c("h1", "h2", "D1", "D2")
  if (switch_cf) {
    z[, `:=`(G1 = h * lo * coast, G2 = h * (1 - lo) * coast,
             F1 = h * lo * forest, F2 = h * (1 - lo) * forest)]
    sw <- c(sw, "G1", "G2", "F1", "F2")
    rhs <- c(sw, lev, CTRL)
  } else {
    rhs <- c(sw, "G_", "F_", lev, CTRL)
  }
  m1 <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                                 paste(rhs, collapse = " + "))),
              z, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full"))
  # 帰無モデル（単一 regime）も feols で出して SSR を突き合わせる。
  # **帰無は switch_cf に依らず同じ**である —— 閾値が無いなら熱の4本
  # （h・D・G_・F_）はすべて単一スロープで入る。V2 でここから G_・F_ を
  # 落としていたのを `stopifnot(rel0 < 1e-8)` が捕まえた（相対差 7.6e-03）。
  rhs0 <- c("h", "D", "G_", "F_", lev, CTRL)
  m0 <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                                 paste(rhs0, collapse = " + "))),
              z, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full"))

  # 検算：速い経路の SSR が feols と一致するか
  rel0 <- abs(sum(resid(m0)^2) / S0 - 1)
  rel1 <- abs(sum(resid(m1)^2) / Smin - 1)
  cat(sprintf("検算 速い経路 対 feols の SSR: 帰無 %.2e、閾値 %.2e（相対差）\n",
              rel0, rel1))
  stopifnot(rel0 < 1e-8, rel1 < 1e-8)

  sl <- rbindlist(lapply(sw, function(v) {
    b <- unname(coef(m1)[v]); e <- unname(se(m1)[v])
    data.table(spec = lab, term = v, coef = b, se = e, t = b / e,
               lo95 = b - 1.96 * e, hi95 = b + 1.96 * e)
  }))
  # regime 間の差の検定（クラスター VCV。これは Wald なので chi^2 で良い）
  dif <- list()
  pairs <- if (switch_cf) list(c("h1","h2"), c("D1","D2"), c("G1","G2"), c("F1","F2"))
           else list(c("h1","h2"), c("D1","D2"))
  for (pr in pairs) {
    V <- vcov(m1)[pr, pr]
    dd <- unname(coef(m1)[pr[1]] - coef(m1)[pr[2]])
    sd <- sqrt(as.numeric(t(c(1, -1)) %*% V %*% c(1, -1)))
    dif[[pr[1]]] <- data.table(spec = lab, pair = paste(pr, collapse = " - "),
                               diff = dd, se = sd, t = dd / sd,
                               p = 2 * pnorm(-abs(dd / sd)))
  }
  dif <- rbindlist(dif)
  cat("\nregime 別スロープ（クラスター頑健。市町村クラスター）\n")
  print(sl[, .(term, coef = round(coef, 8), se = round(se, 8), t = round(t, 2),
               lo95 = round(lo95, 8), hi95 = round(hi95, 8))], row.names = FALSE)
  cat("\nregime 間の差（Wald。クラスター VCV）\n")
  print(dif[, .(pair, diff = round(diff, 8), t = round(t, 2),
                p = signif(p, 3))], row.names = FALSE)
  cat(sprintf("参考 単一 regime の delta = %+.8f (t %+.2f)\n",
              unname(coef(m0)["D"]), unname(coef(m0)["D"] / se(m0)["D"])))

  # --- ブートストラップ（Davies 問題。chi^2 は使えない）---
  pboot <- NA_real_; Fb <- numeric(0)
  if (boot) {
    ids <- unique(z$city_id)
    n_id <- length(ids)
    idx <- split(seq_len(nrow(z)), z$city_id)
    stopifnot(all(lengths(idx) == NY))       # 均衡でないとベクトルを貼り替えられない
    # 残差ベクトルを**丸ごと別の市町村に貼り替える**ので、市町村内の行が
    # 年順でそろっていなければ時点の対応が崩れ、系列相関の保存が壊れる。
    # パネルは既に (city_id, year) で整列しているが、黙って壊れないよう守る。
    stopifnot(all(vapply(idx, function(i) !is.unsorted(z$year[i]), logical(1))))
    e0 <- resid(m0)
    yhat0 <- z$log_yield - e0
    emat <- vapply(ids, function(k) e0[idx[[as.character(k)]]], numeric(NY))
    ord <- unlist(idx[as.character(ids)], use.names = FALSE)
    Fb <- numeric(B_BOOT)
    for (b in seq_len(B_BOOT)) {
      if (wild) {
        v <- sample(c(-1, 1), n_id, replace = TRUE)
        estar <- as.numeric(emat * rep(v, each = NY))
      } else {
        dr <- sample.int(n_id, n_id, replace = TRUE)
        estar <- as.numeric(emat[, dr, drop = FALSE])
      }
      ystar <- numeric(nrow(z))
      ystar[ord] <- yhat0[ord] + estar
      yd <- as.numeric(demean(data.table(y = ystar), fe)[[1]])
      s0b <- ssr_of(yd, X0, Xfix)
      sgb <- vapply(Xg_list, function(Xg) ssr_of(yd, Xg, Xfix), 0)
      smb <- min(sgb)
      Fb[b] <- (s0b - smb) / (smb / (nrow(z) - K1))
      if (b %% 50 == 0) cat(sprintf("  bootstrap %d / %d\n", b, B_BOOT))
    }
    pboot <- mean(Fb >= Fstat)
    cat(sprintf("\n%s（%d 回、個体ブロック%s）: p = %.4f\n",
                if (wild) "ワイルド・クラスター" else "ブロック・ブートストラップ",
                B_BOOT, if (wild) "・Rademacher" else "・残差ベクトル貼り替え", pboot))
    cat(sprintf("  F* の分位: 50%% %.2f / 75%% %.2f / 90%% %.2f / 95%% %.2f / 99%% %.2f（観測 F = %.3f）\n",
                quantile(Fb, .5), quantile(Fb, .75), quantile(Fb, .9),
                quantile(Fb, .95), quantile(Fb, .99), Fstat))
    cat(sprintf("  観測 F は F* 分布の %.1f パーセンタイルに当たる。\n",
                100 * mean(Fb < Fstat)))
    # 素の Wald と比べる。**ここが Hansen から取る本体である**。
    dw <- dif[grepl("^h1", pair)]
    if (nrow(dw) == 1) {
      cat(sprintf(paste0("  参考 素の Wald（gamma を探索したことを織り込まない）は ",
                         "p = %.4g。\n"), dw$p))
      cat(sprintf("  → **切れ目を探索した分を織り込むと p は %.4f になる（%.0f 倍）。**\n",
                  pboot, pboot / dw$p))
    }
  }

  list(test = data.table(spec = lab, n = nrow(z), n_city = uniqueN(z$city_id),
                         n_grid = length(grid), trim_hi = trim_hi,
                         gamma_hat = g_hat,
                         pct_lo = 100 * mean(z$q <= g_hat),
                         S0 = S0, S_min = Smin, sigma2 = sig2, F = Fstat,
                         p_boot = pboot, wild = wild,
                         delta_single = unname(coef(m0)["D"]),
                         t_single = unname(coef(m0)["D"] / se(m0)["D"])),
       grid = data.table(spec = lab, gamma = grid, SSR = Sg),
       slopes = sl, diff = dif, Fb = Fb)
}

# -----------------------------------------------------------------------------
# 本体
# -----------------------------------------------------------------------------
cat("\n==================== 閾値回帰 ====================\n")
cat("帰無は beta_1 = beta_2（閾値効果なし）。F = (S0 - S(gamma_hat)) / sigma^2 で、\n")
cat("**chi^2 ではない**（Davies 問題）。p 値は個体ブロック・ブートストラップで出す。\n")

R <- list()
R$V1 <- run_spec(bal, "obs_HDD35", FALSE,
                 "V1 均衡核・曝露=HDD35・h と D を切る（本命）")
R$V2 <- run_spec(bal, "obs_HDD35", TRUE,
                 "V2 均衡核・曝露=HDD35・coast/forest も切る")
R$V3 <- run_spec(bal, "obs_HD35", FALSE,
                 "V3 均衡核・曝露=HD35（本番の曝露）・閾値変数は HDD35")
R$V4 <- run_spec(s, "obs_HDD35", FALSE,
                 "V4 全標本・曝露=HDD35（原典の前提から外れる。確認用）",
                 boot = FALSE)
R$V5 <- run_spec(bal, "obs_HDD35", FALSE,
                 "V5 均衡核・ワイルド・クラスター版（分散不均一に備える）",
                 wild = TRUE)

TEST <- rbindlist(lapply(R, function(z) z$test))
sv(TEST, "t33_test")
sv(rbindlist(lapply(R, function(z) z$grid)), "t33_grid")
sv(rbindlist(lapply(R, function(z) z$slopes)), "t33_slopes")
sv(rbindlist(lapply(R, function(z) z$diff)), "t33_diff")
sv(rbindlist(lapply(names(R), function(k)
  if (length(R[[k]]$Fb)) data.table(spec = R[[k]]$test$spec, rep = seq_along(R[[k]]$Fb),
                                    F_boot = R[[k]]$Fb) else NULL)), "t33_boot")

cat("\n==================== まとめ ====================\n")
print(TEST[, .(spec, n, n_city, gamma_hat = round(gamma_hat, 4),
               pct_lo = round(pct_lo, 1), F = round(F, 3),
               p_boot = round(p_boot, 4),
               delta_single = round(delta_single, 8),
               t_single = round(t_single, 2))], row.names = FALSE)

# -----------------------------------------------------------------------------
# 感度：トリミングと格子の細かさ
# -----------------------------------------------------------------------------
cat("\n==================== 感度（トリミング・格子）====================\n")
SEN <- list()
for (tr in c(0.05, 0.10, 0.15)) {
  for (ng in c(50L, 100L, 200L)) {
    r <- run_spec(bal, "obs_HDD35", FALSE,
                  sprintf("感度 trim=%.2f grid=%d", tr, ng),
                  trim_hi = tr, n_grid = ng, boot = FALSE)
    SEN[[paste(tr, ng)]] <- r$test
  }
}
SEN <- rbindlist(SEN)
cat("\n")
print(SEN[, .(trim_hi, n_grid, gamma_hat = round(gamma_hat, 4),
              pct_lo = round(pct_lo, 1), F = round(F, 3))], row.names = FALSE)
sv(SEN, "t33_sensitivity")
cat(sprintf("\ngamma_hat の範囲 %.4f 〜 %.4f、F の範囲 %.3f 〜 %.3f\n",
            min(SEN$gamma_hat), max(SEN$gamma_hat), min(SEN$F), max(SEN$F)))

cat("\n==================== 出力 ====================\n")
OUTS <- c("t33_balance", "t33_test", "t33_grid", "t33_slopes", "t33_diff",
          "t33_boot", "t33_sensitivity")
have <- sort(sub("\\.csv$", "", grep("^t33_.*\\.csv$", list.files(OUT_DIR),
                                     value = TRUE)))
cat(sprintf("一覧 %d 本: %s\n", length(OUTS), paste(sort(OUTS), collapse = ", ")))
stopifnot(setequal(have, OUTS))
cat("一覧と実際の出力が一致\n")

sink(); close(con)
cat("出力: research/model/output/t33_*.csv\n")
