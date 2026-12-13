# =============================================================================
# T33: 用量方向の閾値回帰（Hansen 1999 の枠組みを借りる）
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t33_hansen_threshold.R
#
# 出力 : research/model/output/t33_{balance,test,grid,slopes,diff,boot,sensitivity,trim}.csv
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
# 検算が落ちたときもログを閉じる（45分走った末に stopifnot で止まると、
# on.exit が無ければログが書きかけのまま残る）。
on.exit({ try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)
sv <- function(x, nm) fwrite(x, file.path(OUT_DIR, paste0(nm, ".csv")), bom = TRUE)

BASE_SEED <- 20261212L
# **種はスペックごとにラベルから決める。** 単一のグローバル種だと、スペックを
# 1本挿入しただけで下流すべての乱数列がずれ、**公表済みの p が黙って変わる**
# （実際 V6-V8 を足したとき V5 が 0.1089 -> 0.1010 と動いた）。ラベルのハッシュを
# 種にすれば、**挿入順に依らず各スペックの p が再現する**。
spec_seed <- function(lab) BASE_SEED + sum(utf8ToInt(lab)) %% 100000L
set.seed(BASE_SEED)
# 原典の応用は 300 回だが、**300 では p が 5% をまたぐかどうかを判定できない**。
# p = 0.03 は 9/300 で MC 標準誤差 ≒ 0.0098（95% 区間 0.016-0.056）なので、
# 「ワイルドでは 5% を切る」が乱数の揺れと区別できない（レビュー所見2）。
# 内側ループを FWL の2段階にして速くしたので 2,000 回を回せる。
B_BOOT  <- 2000L
N_GRID  <- 100L               # gamma の格子点数（観測統計量とブートストラップで**同一**）
# **両側のトリミング。** 初版は高 regime にだけ下限を置いていたが、
# **低 regime の識別標本は {0 < q <= gamma} であって {q <= gamma} ではない**
# （q = 0 の行は h = 0 なので h1 に寄与しない。§0.6）。片側だけだと格子の
# 最初の数点が「低 regime に1観測」という退化点になり、それが毎回の反復で
# min に入って F* の右裾を太らせる（V3 で約24観測だけで最大低下幅の 22%）。
# **正の q の両側**で切る（レビュー所見3）。
TRIM_POS <- 0.10              # 正の q の両側に最低 10%（感度で 0.05・0.15・片側版）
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
# **検算9: HD35 と HDD35 のゼロが一致するか。**
# 「q = 0 の行は h = 0 なので h1 の回帰子にゼロが入る」という足場は、
# h != q の交差閾値版（V3）でも成り立つ必要がある（レビュー所見4）。
n_hd_only  <- d[obs_HD35 > 0 & obs_HDD35 == 0, .N]
n_hdd_only <- d[obs_HD35 == 0 & obs_HDD35 > 0, .N]
cat(sprintf("検算9 ゼロの同値: HD35>0 かつ HDD35=0 は %d 行、逆は %d 行（%d 行中）\n",
            n_hd_only, n_hdd_only, nrow(d)))
stopifnot(n_hd_only == 0L, n_hdd_only == 0L)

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
build <- function(dat, hv, qv = "obs_HDD35") {
  z <- copy(dat)
  z[, h := get(hv)]
  # **閾値変数は既定で obs_HDD35（連続）だが、h と同じにもできる。**
  # h != q だと「切れ目は度日空間、傾きは日数」という交差閾値になり、
  # gamma_hat の単位が h の単位ではなくなる（V3）。T28 の未決点は日数空間の
  # 切れ目なので、h = q = obs_HD35 の自己閾値版（V6）も要る。
  z[, q := get(qv)]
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

# ブートストラップ用の速い経路（FWL をもう一段）。
#   SSR = || M_fix y - P_{M_fix Xg} M_fix y ||^2
# なので、Xfix を落とした y~ と Xg~ を用意すれば、各 gamma は Xg~ の薄い Q
# （2〜4列）との内積だけで済む。gamma 依存の列は x も q も固定なので
# **格子ごとに一度**直交化すれば、反復では y~ を作り直すだけでよい。
# これで 1反復あたり 100回の 3672x77 回帰が、1回の射影＋100回の内積になる。
thinQ <- function(Z) {
  qz <- qr(Z)
  qr.Q(qz)[, seq_len(qz$rank), drop = FALSE]
}

# -----------------------------------------------------------------------------
# 1スペック分の推定
# -----------------------------------------------------------------------------
run_spec <- function(dat, hv, switch_cf, lab, trim_pos = TRIM_POS,
                     n_grid = N_GRID, boot = TRUE, wild = FALSE,
                     one_sided = FALSE, qv = "obs_HDD35") {
  bd <- build(dat, hv, qv)
  z <- bd$dat; lev <- bd$lev
  fe <- z[, .(city_id, year)]

  # gamma の格子：**正の q の上**に取る。
  # 両側トリミングは**正の q の分位**で切る —— 低 regime のスロープ h1 を
  # 識別するのは {0 < q <= gamma} なので、そこに最低 trim_pos を残さないと
  # 退化点が格子に入る。高 regime {q > gamma} も同じ割合を要求する。
  qq <- z$q
  pos <- sort(unique(qq[qq > 0]))
  qpos <- qq[qq > 0]
  if (one_sided) {
    # 初版の片側版（比較用に残す）。高 regime にだけ下限を置く。
    lo_cut <- min(pos)
    hi_cut <- as.numeric(quantile(qq, 1 - trim_pos))
  } else {
    lo_cut <- as.numeric(quantile(qpos, trim_pos))
    hi_cut <- as.numeric(quantile(qpos, 1 - trim_pos))
  }
  cand <- pos[pos >= lo_cut & pos <= hi_cut]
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

  # ブートストラップ用に Xfix を落とした版を用意する（格子ごとに一度）
  resid_fix <- function(v) .lm.fit(Xfix, v)$residuals
  Qg_list <- lapply(Xg_list, function(Xg) thinQ(apply(Xg, 2, resid_fix)))
  Q0 <- thinQ(apply(X0, 2, resid_fix))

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
  # ラベルは「格子の範囲」である。**q の正値の範囲ではない**（上端はトリミングの
  # 切れ目であって max(q) ではない。レビュー所見5）。
  cat(sprintf("標本 %d 行 / %d 市町村、**格子の範囲** %.6f 〜 %.6f（%d 点）"
              , nrow(z), uniqueN(z$city_id), min(grid), max(grid), length(grid)))
  cat(sprintf("。q の正値は %.6f 〜 %.6f（%d 個）\n",
              min(pos), max(pos), length(pos)))
  # **「尽くしている」かどうかは「トリム後の候補」と比べて判断する。**
  # トリム前の相異値と比べると、日数版（トリム後12個）と度日版（トリム前2343個）で
  # 分母の取り方が食い違う（レビュー所見10）。
  cat(sprintf("  候補: トリム後 %d 個 / 正の相異値 %d 個 → 格子 %d 点は候補の %.1f%%",
              length(cand), length(pos), length(grid), 100 * length(grid) / length(cand)))
  cat(if (length(grid) >= length(cand)) "（**窓内の候補を尽くしている**）\n" else
      sprintf("（**部分標本。候補のうち %d 個は探索していない**）\n",
              length(cand) - length(grid)))
  if (max(cand) < max(pos))
    cat(sprintf("  **注意: トリミングにより %g 超の候補 %d 個は最初から探索範囲外**\n",
                max(cand), sum(pos > max(cand))))
  cat(sprintf("閾値変数 q = %s、曝露 h = %s → %s（gamma_hat の単位: %s）\n",
              qv, hv, if (identical(qv, hv)) "**自己閾値**" else "**交差閾値**",
              if (identical(qv, hv)) "h と同じ" else sprintf("%s", qv)))
  if (!identical(qv, hv))
    cat("  **注意: 交差閾値なので gamma_hat を h の単位で読んではいけない。**\n")
  if (length(pos) < 50)
    cat(sprintf(paste0("  q は離散（相異値 %d、うち正 %d）。**Assumption 8",
                       "（q = gamma を排除）に抵触する**ので、同値は\n",
                       "  I(q <= gamma) の規約で低 regime に入れる\n"),
                length(unique(qq)), length(pos)))
  cat(sprintf("トリミング: %s、正の q の両側に最低 %.0f%%"
              , if (one_sided) "**片側（初版。比較用）**" else "両側",
              100 * trim_pos))
  cat(sprintf(" → 低 regime の識別標本 %.1f%%、高 regime %.1f%%\n",
              100 * mean(z$q > 0 & z$q <= min(grid)),
              100 * mean(z$q > max(grid))))
  pct_zero <- 100 * mean(z$q == 0)
  pct_lo_pos <- 100 * mean(z$q > 0 & z$q <= g_hat)
  cat(sprintf("gamma_hat = %.4f（低 regime %.1f%% = ゼロ %.1f%% ＋ 正で閾値以下 %.1f%%、"
              , g_hat, 100 * mean(z$q <= g_hat), pct_zero, pct_lo_pos))
  cat(sprintf("高 regime %.1f%%）\n", 100 * mean(z$q > g_hat)))
  # **「識別しているのは…だけ」とは書かない**（言いすぎ）。この割合が literal に
  # 指しているのは「h1 の回帰子 h*I(q <= gamma) がゼロでない行の割合」である。
  # q = 0 の行はその列にゼロを置くが無関係ではない —— FE の下では列の市町村平均・
  # 年平均を押し下げ、ゼロでない行の within 変動そのものを動かす。
  cat(sprintf(paste0("  **h1 の回帰子 h*I(q <= gamma) がゼロでないのは「正で閾値以下」の ",
                     "%.1f%% 分の行だけ**\n"), pct_lo_pos))
  cat("  （q = 0 の行はその列にゼロを置く。ただし FE の平均を通じて\n")
  cat("   ゼロでない行の within 変動には効くので、無関係ではない）\n")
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
  # ブートストラップ用の更に速い経路（FWL 2段階）も、同じ SSR を返すか確かめる。
  yt0 <- resid_fix(ydm); yy0 <- sum(yt0^2)
  f0 <- yy0 - sum(crossprod(Q0, yt0)^2)
  f1 <- yy0 - sum(crossprod(Qg_list[[gi]], yt0)^2)
  cat(sprintf("検算 FWL2段 対 1段の SSR: 帰無 %.2e、閾値 %.2e（相対差）\n",
              abs(f0 / S0 - 1), abs(f1 / Smin - 1)))
  stopifnot(abs(f0 / S0 - 1) < 1e-8, abs(f1 / Smin - 1) < 1e-8)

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
  # **所見1：素の Wald は同時検定でなければ比較にならない。**
  # F とブートストラップ p は beta_1 = beta_2 の**全体**（V1/V3/V5 は2制約、
  # V2 は4制約）を検定しているのに、初版は h1 - h2 の単独 Wald（1制約）と
  # 比べていた。制約の本数の差を「gamma を探索した分」に混ぜてはいけない。
  np <- length(pairs)
  R <- matrix(0, np, length(coef(m1)))
  cn <- names(coef(m1))
  for (k in seq_len(np)) {
    R[k, match(pairs[[k]][1], cn)] <- 1
    R[k, match(pairs[[k]][2], cn)] <- -1
  }
  Rb <- R %*% coef(m1)
  RV <- R %*% vcov(m1) %*% t(R)
  w_joint <- as.numeric(t(Rb) %*% solve(RV) %*% Rb)
  p_joint <- pchisq(w_joint, np, lower.tail = FALSE)
  cat("\nregime 別スロープ（クラスター頑健。市町村クラスター）\n")
  print(sl[, .(term, coef = round(coef, 8), se = round(se, 8), t = round(t, 2),
               lo95 = round(lo95, 8), hi95 = round(hi95, 8))], row.names = FALSE)
  cat("\nregime 間の差（Wald。クラスター VCV）\n")
  print(dif[, .(pair, diff = round(diff, 8), t = round(t, 2),
                p = signif(p, 3))], row.names = FALSE)
  cat(sprintf("**同時 Wald（%d 制約。これが F と同じ帰無である）: chi2(%d) = %.3f、p = %.4g**\n",
              np, np, w_joint, p_joint))
  cat(sprintf("  （単独の %s は p = %.4g だが、**制約の本数が違うので F と比べてはいけない**）\n",
              dif$pair[1], dif$p[1]))
  cat(sprintf("参考 単一 regime の delta = %+.8f (t %+.2f)\n",
              unname(coef(m0)["D"]), unname(coef(m0)["D"] / se(m0)["D"])))

  # --- ブートストラップ（Davies 問題。chi^2 は使えない）---
  pboot <- NA_real_; Fb <- numeric(0)
  if (boot) {
    set.seed(spec_seed(lab))   # **挿入順に依らない種**（上の spec_seed 参照）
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
      yt <- resid_fix(yd)                 # Xfix を落とす（1反復に1回）
      yy <- sum(yt^2)
      s0b <- yy - sum(crossprod(Q0, yt)^2)
      smb <- yy - max(vapply(Qg_list, function(Q) sum(crossprod(Q, yt)^2), 0))
      Fb[b] <- (s0b - smb) / (smb / (nrow(z) - K1))
      if (b %% 500 == 0) cat(sprintf("  bootstrap %d / %d\n", b, B_BOOT))
    }
    # **(1 + #{F* >= F}) / (B + 1)** が標準。mean() だと 0 を返しうる
    # （そうなると下の「%.1f 倍」が 0 倍になり、探索で p が縮んだと読めてしまう）。
    pboot <- (1 + sum(Fb >= Fstat)) / (B_BOOT + 1)
    cat(sprintf("\n%s（%d 回、個体ブロック%s）: p = %.4f\n",
                if (wild) "ワイルド・クラスター" else "ブロック・ブートストラップ",
                B_BOOT, if (wild) "・Rademacher" else "・残差ベクトル貼り替え", pboot))
    cat(sprintf("  F* の分位: 50%% %.2f / 75%% %.2f / 90%% %.2f / 95%% %.2f / 99%% %.2f（観測 F = %.3f）\n",
                quantile(Fb, .5), quantile(Fb, .75), quantile(Fb, .9),
                quantile(Fb, .95), quantile(Fb, .99), Fstat))
    cat(sprintf("  観測 F は F* 分布の %.1f パーセンタイルに当たる。\n",
                100 * mean(Fb < Fstat)))
    # 素の Wald と比べる。**ここが Hansen から取る本体である**。
    # **同じ帰無・同じ制約数の同時 Wald と比べる**（所見1）。
    cat(sprintf(paste0("  同時 Wald（%d 制約。gamma を探索したことを織り込まない）",
                       "は p = %.4g。\n"), np, p_joint))
    cat(sprintf("  → **切れ目を探索した分を織り込むと p は %.4f になる（%.1f 倍）。**\n",
                pboot, pboot / p_joint))
  }

  list(test = data.table(spec = lab, n = nrow(z), n_city = uniqueN(z$city_id),
                         n_grid = length(grid), trim_pos = trim_pos,
                         one_sided = one_sided, hv = hv, qv = qv,
                         self_thresh = identical(qv, hv),
                         gamma_hat = g_hat,
                         pct_lo = 100 * mean(z$q <= g_hat),
                         S0 = S0, S_min = Smin, sigma2 = sig2, F = Fstat,
                         p_boot = pboot, wild = wild,
                         n_restr = np, wald_joint = w_joint, p_wald_joint = p_joint,
                         p_wald_h = dif$p[1],
                         boot_se = if (is.na(pboot)) NA_real_ else
                           sqrt(pboot * (1 - pboot) / B_BOOT),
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
# **V6: h = q = obs_HD35 の自己閾値。T28 の「11日」に日数の単位で答える。**
# 離散な q なので Assumption 7・8 には抵触するが、方針文書 §0.2 のとおり
# 帰無の下では gamma が存在しないので検定には連続性要件が効かない。
R$V6 <- run_spec(bal, "obs_HD35", FALSE,
                 "V6 均衡核・曝露=HD35・**閾値変数も HD35（自己閾値。日数の単位）**",
                 qv = "obs_HD35")

# **V7: V1（度日）を V6 と同じ格子点数（12点）で走らせる。**
# V6 の p が小さいのは「日数という単位」のせいか、それとも
# 「候補の切れ目が 12個しかない ＝ 探索空間が狭い」せいかを切り分ける。
# Davies の罰は実際に探索した分だけ付くので、格子を狭めれば p は下がるはずである。
R$V7 <- run_spec(bal, "obs_HDD35", FALSE,
                 "V7 均衡核・曝露=HDD35・**格子12点（V6 と同じ探索空間の広さ）**",
                 n_grid = 12L)

# **V6a/V6b: 日数版の trim を動かしたときの p。**
# gamma_hat が trim に依らないのは窓が入れ子だから（[1,16]⊃[1,12]⊃[1,10] が
# すべて下端 1 と最小点 5日 を含むので F は構成上一致する）。**p は別物で、
# 候補の数が 16/12/10 と変わる分だけ Davies の罰が変わる。** そこを測る。
R$V6a <- run_spec(bal, "obs_HD35", FALSE,
                  "V6a 日数・自己閾値・trim=0.05（候補16個）",
                  trim_pos = 0.05, qv = "obs_HD35")
R$V6b <- run_spec(bal, "obs_HD35", FALSE,
                  "V6b 日数・自己閾値・trim=0.15（候補10個）",
                  trim_pos = 0.15, qv = "obs_HD35")

# **V8: V1（度日）を格子400点で走らせる。**
# V1 の 100点は 2,343 個の相異値からの**部分標本**にすぎない。原典の手続きは
# 相異値すべてを探索するので、格子を粗くすると Davies の罰を**過小評価**する。
# p が格子点数とともに上がるなら、V1 の 0.0895 は下限であり「支持されない」は
# 安全側の結論になる。V7(12点) -> V1(100点) -> V8(400点) で単調性を確かめる。
R$V8 <- run_spec(bal, "obs_HDD35", FALSE,
                 "V8 均衡核・曝露=HDD35・**格子400点（罰の単調性の確認）**",
                 n_grid = 400L)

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
                  sprintf("感度 両側 trim=%.2f grid=%d", tr, ng),
                  trim_pos = tr, n_grid = ng, boot = FALSE)
    SEN[[paste("two", tr, ng)]] <- r$test
  }
}
# 初版の片側トリミング（比較用）。**これが F* の右裾を太らせていた**。
for (ng in c(50L, 100L, 200L)) {
  r <- run_spec(bal, "obs_HDD35", FALSE,
                sprintf("感度 片側（初版） trim=0.10 grid=%d", ng),
                trim_pos = 0.10, n_grid = ng, boot = FALSE, one_sided = TRUE)
  SEN[[paste("one", ng)]] <- r$test
}
# **V6（自己閾値・日数）の gamma_hat が 5日で安定するか。**
# 候補は整数なので格子点数ではなく trim だけを動かす。
for (tr in c(0.05, 0.10, 0.15)) {
  r <- run_spec(bal, "obs_HD35", FALSE,
                sprintf("感度 自己閾値HD35 trim=%.2f", tr),
                trim_pos = tr, boot = FALSE, qv = "obs_HD35")
  SEN[[paste("hd35", tr)]] <- r$test
}
SEN <- rbindlist(SEN)
cat("\n")
print(SEN[, .(one_sided, trim_pos, n_grid, gamma_hat = round(gamma_hat, 4),
              pct_lo = round(pct_lo, 1), F = round(F, 3))], row.names = FALSE)
sv(SEN, "t33_sensitivity")
# 両側 対 片側を独立した表に出す（結論に効くのでここだけ切り出す）
sv(SEN[n_grid == 100L, .(one_sided, trim_pos, gamma_hat, pct_lo, F)], "t33_trim")
# **曝露ごとに分けて出す。** 一緒くたにすると 0.65（度日）と 5.0（日数）が
# 同じ範囲に並び、**単位の違う量を混ぜた無意味な行**になる（レビュー所見1）。
cat("\n")
for (hvv in unique(SEN$hv)) {
  g <- SEN[hv == hvv]
  cat(sprintf("[%s] gamma_hat %.4f 〜 %.4f、F %.3f 〜 %.3f（%d セル）\n",
              hvv, min(g$gamma_hat), max(g$gamma_hat), min(g$F), max(g$F), nrow(g)))
}

cat("\n==================== 出力 ====================\n")
OUTS <- c("t33_balance", "t33_test", "t33_grid", "t33_slopes", "t33_diff",
          "t33_boot", "t33_sensitivity", "t33_trim")
have <- sort(sub("\\.csv$", "", grep("^t33_.*\\.csv$", list.files(OUT_DIR),
                                     value = TRUE)))
cat(sprintf("一覧 %d 本: %s\n", length(OUTS), paste(sort(OUTS), collapse = ", ")))
# 他タスクが同じ接頭辞で出した古いファイルがあっても、走り終えた結果を捨てない。
# **45分走った末に出力点検の stopifnot で止めるのは割に合わない**（所見6）。
miss <- setdiff(OUTS, have); extra <- setdiff(have, OUTS)
if (!length(miss) && !length(extra)) {
  cat("一覧と実際の出力が一致\n")
} else {
  if (length(miss))  cat(sprintf("**不一致: 一覧にあるが出ていない: %s**\n",
                                 paste(miss, collapse = ", ")))
  if (length(extra)) cat(sprintf("**不一致: 出ているが一覧に無い: %s**\n",
                                 paste(extra, collapse = ", ")))
}

sink(); close(con)
cat("出力: research/model/output/t33_*.csv\n")
