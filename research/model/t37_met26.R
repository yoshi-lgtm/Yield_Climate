# =============================================================================
# T37: 指標軸 — 農学標準 MET26 を本番 HD35 と同じ機械に通す
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t37_met26.R
#
# 入力 : research/model/kanto_panel_2000_2023.csv
#        results/city_centroids.csv / city_coastdist.csv / city_forest.csv
#        research/model/output/t18_by_year.csv（あれば検算2で突合）
# 出力 : research/model/output/t37_*.csv と t37_log.txt
#
# -----------------------------------------------------------------------------
# なぜやるか（2026年12月14日の文献確認を受けて）
# -----------------------------------------------------------------------------
# `261102_outline.md` §4.4 の訂正で、本稿の曝露の出所がねじれていることが確定した
# —— **窓は農学由来（実測出穂アンカー）だが、閾値 35℃ は気象庁の予報用語「猛暑日」
# であって農学の損傷閾値ではない。** 農学側の標準は MET26（出穂後20日間・日平均
# 気温・26℃超過度日。森田 2008、農水省 2006、Hasegawa et al. 2025）である。
#
# そして本稿自身の T34b が、棄却はまるごと「35℃未満は参照と同じ」の側から来ている
# （p 7.1e-08、35以上の3ビンは互いに等しく p 0.285）と示した。**損傷閾値が 35 より
# ずっと下にあることを、本稿は HD35 の空間で既に示している。**
#
# → 審査で必ず出る問い「MET26 は既にパネルにあるのに、なぜ走らせていないのか」に
#   答えが無い。本タスクはその1点を閉じる。
#
# -----------------------------------------------------------------------------
# 設計：2×2（窓 × 指標）。S1 §2.1 が指摘した3軸同時比較を繰り返さない
# -----------------------------------------------------------------------------
# 旧 horse race の「HD35 vs HDD26」は**閾値(35/26)・関数形(日数/度日)・気温変数
# (max/mea) の3つが同時に違う**比較で、どの軸も識別していなかった（S1 §2.1）。
# 本タスクは**窓と指標を直交させる**ので、少なくとも窓の軸は分離される。
#
#                    指標 = 日数・日最高・35      指標 = 度日・日平均・26
#   窓 = 実測登熟期   obs_HD35   ← **本番**        obs_HDD26
#   窓 = 出穂後20日   c20_HD35                     c20_HDD26  ← **MET26**
#
# 残る1軸（度日 対 日数）は指標定義の中に束ねたまま動かさない。分離は T33 が
# 既に HD35 の空間でやっている（日数 p 0.0110 / 度日 p 0.0875）。
#
# `c20_HDD26` が MET26 そのものであることは検算3で確かめる（窓長が全行 20 日、
# かつ `06phenology_heat.py:63,238` の RIPEN_DAYS=20・max(TMP_mea-26,0)）。
#
# -----------------------------------------------------------------------------
# 何を出すか（3つだけ。全チェーンは回さない）
# -----------------------------------------------------------------------------
#   (1) 本番 R3 のプール推定  …… スケールが違うので delta ではなく
#                                 effect_sd = delta * sd(D) で比べる
#   (2) 年軸の恒等式分解      …… 主項%・汚染項%・omega_2010・負の重み・HHI・同質性
#   (3) 用量ビン軸の比例性検定 …… 交差項が h について線形か（RQ1）
#
# -----------------------------------------------------------------------------
# **判定基準（推定の前に宣言する。`261102_outline.md` §10・§5.2 の規律）**
# -----------------------------------------------------------------------------
# 本稿は統制の選択で chi2 最良スペックを撤回している（T18 §1）。処置変数で同じ
# ことをやらないために、出力を見る前に次を固定する。
#
#   【宣言1】**本番変数は替えない。** MET26 の方が delta が大きかろうが t が
#            立とうが within-R2 が高かろうが、`obs_HD35` を本番に据え置く。
#            T37 はロバストネス1段であって horse race ではない。被説明変数を
#            見て処置変数を選ぶのは、本稿が §5.2 で禁じた post-selection である。
#
#   【宣言2】結果の読み方を先に割り当てる。
#            (a) 恒等式・重みの集中が MET26 でも同じ picture
#                → **§2.2 の「重みの集中は気候被害関数という設計クラスの性質」が
#                  断言から検証済みの主張に昇格する。** これが本タスクの狙い。
#                  S1 §2.3 が立てた弱点（「ゼロ過剰はデータの性質ではなく研究者が
#                  回しているダイヤル」。HD35 のゼロ率 37.1% 対 HDD26 の 4.8%）を
#                  直接潰せる唯一の実験である。
#            (b) 主項%・汚染項%・omega_2010 が大きく動く
#                → **§8.3 の限界**として書く。「集中は閾値の選び方の関数である」
#                  という別の主張になる（S1 §2.3 の後半）。本番は替えない。
#            (c) 比例性が MET26 では棄却されない
#                → **§8.3 の限界**。RQ1 の非線形は日数空間の性質だと書く。
#                  T33（日数 p 0.0110 / 度日 p 0.0875）と同じ向きの結果になる。
#
#   【宣言3】**用量ビンの境界は結果を見てから動かさない。** HD35 系は T22 の
#            事前宣言 BRK = (-1,0,2,5,10,Inf) をそのまま使う。HDD26 系は単位が
#            違うので、**obs_HD35 のビンが本標本で実現している累積シェアに
#            合わせた分位点**を境界に採る（＝標本の幾何を揃える）。実現シェアは
#            検算4 で表に出す。閾値を当てに行く切り方（35 を含む格子など）は
#            T34b が既にやっているので本タスクでは触らない。
#
#   【宣言4】**標本は4セル共通**に固定する。窓・指標で欠測が違う場合に、差が
#            指標由来か標本由来か分からなくなるのを防ぐ（T16 の keys と同じ処方）。
#            本番値の再現だけは `obs_HD35` 自身の標本で別に確かめる（検算2）。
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
T18   <- pick(c("research/model/output/t18_by_year.csv",
                "Yield_Climate/research/model/output/t18_by_year.csv"))
OUT_DIR <- "research/model/output"
stopifnot(!is.na(PANEL), !is.na(CENTR), !is.na(CDIST), !is.na(FRST))

CTRL   <- c("GSR_78", "APCP_78")       # 本番と同じ固定暦月の統制（T16 検算4 の通り）
HEAT   <- "obs_HD35"                   # 本番。宣言1 により不変
CONLEY <- 50
# T22 の事前宣言ビン（HD35 系に使う）
BRK <- c(-1, 0, 2, 5, 10, Inf)
LAB <- c("b0", "b1_2", "b3_5", "b6_10", "b11p")

# 公表値（検算2）
PUB_DELTA <- 0.00158047567379567
PUB_OMEGA_2010 <- 0.272658

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
con <- file(file.path(OUT_DIR, "t37_log.txt"), open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)
# 検算の stopifnot が落ちても sink を必ず戻す（他タスクと同じ処方。t33:61・t34b:131）
fin <- function() {
  while (sink.number() > 0) sink()
  if (isOpen(con)) close(con)
}
on.exit(fin(), add = TRUE)
save <- function(dt, name) fwrite(dt, file.path(OUT_DIR, paste0(name, ".csv")), bom = TRUE)

cat("=============================================================\n")
cat(" T37: 指標軸 — MET26 を本番 HD35 と同じ機械に通す\n")
cat("=============================================================\n")

# -----------------------------------------------------------------------------
# セルの定義（2×2）
# -----------------------------------------------------------------------------
CELLS <- list(
  list(tag = "obs_HD35",  lab = "A. 実測登熟期 × 日数/日最高/35（**本番**）",
       win = "実測登熟期(43-62日)", idx = "日数・日最高・35", fam = "HD35"),
  list(tag = "c20_HD35",  lab = "B. 出穂後20日 × 日数/日最高/35",
       win = "出穂後20日",          idx = "日数・日最高・35", fam = "HD35"),
  list(tag = "obs_HDD26", lab = "C. 実測登熟期 × 度日/日平均/26",
       win = "実測登熟期(43-62日)", idx = "度日・日平均・26", fam = "HDD26"),
  list(tag = "c20_HDD26", lab = "D. 出穂後20日 × 度日/日平均/26（**MET26**）",
       win = "出穂後20日",          idx = "度日・日平均・26", fam = "HDD26")
)
HVARS <- vapply(CELLS, function(z) z$tag, "")

# -----------------------------------------------------------------------------
# データ（宣言4：4セル共通標本）
# -----------------------------------------------------------------------------
d0 <- fread(PANEL, encoding = "UTF-8")
d0 <- merge(d0, fread(CENTR, encoding="UTF-8")[, .(city_id, lon, lat)], by="city_id")
d0 <- merge(d0, fread(CDIST, encoding="UTF-8")[, .(city_id, coast = coast_km)], by="city_id")
d0 <- merge(d0, fread(FRST , encoding="UTF-8")[, .(city_id, forest = forest_nbr)], by="city_id")
stopifnot(all(HVARS %in% names(d0)))

CMN <- c("log_yield", "consol30", "coast", "forest", CTRL,
         "city_id", "year", "lon", "lat")
vall <- c(CMN, HVARS)
dc <- d0[complete.cases(d0[, ..vall])]
cat(sprintf("\n共通標本: %d 行、%d 市町村、%d 年（%d-%d）\n",
            nrow(dc), uniqueN(dc$city_id), uniqueN(dc$year),
            min(dc$year), max(dc$year)))

# -----------------------------------------------------------------------------
# 宣言3：HDD26 系のビン境界を obs_HD35 の実現シェアに合わせて作る
# -----------------------------------------------------------------------------
# 被説明変数は一切見ていない（曝露の分布だけから作る）。
probs <- vapply(BRK[2:(length(BRK) - 1)],
                function(e) mean(dc[[HEAT]] <= e), 0)
cat("\nビン境界の作り方（宣言3）\n")
cat(sprintf("  obs_HD35 の事前宣言ビンが実現している累積シェア: %s\n",
            paste(sprintf("%.4f", probs), collapse = " / ")))

brk_for <- function(fam, x) {
  if (fam == "HD35") return(BRK)
  q <- as.numeric(quantile(x, probs = probs, names = FALSE, type = 7))
  if (any(diff(q) <= 0)) stop("分位点が単調でない。境界を作れない")
  c(-Inf, q, Inf)
}

# -----------------------------------------------------------------------------
# 共通の道具（T22 と同一。係数名は fixest の "f::level:x" 形式）
# -----------------------------------------------------------------------------
idx_of <- function(mm, fac, v) {
  parts <- strsplit(names(coef(mm)), ":", fixed = TRUE)
  ok <- vapply(parts, function(z) length(z) >= 4 && z[1] == fac && z[4] == v, logical(1))
  i <- which(ok)
  list(idx = i, lev = vapply(parts[i], function(z) z[3], character(1)))
}
wald_equal <- function(b, V) {
  K <- length(b); if (K < 2) return(c(NA_real_, NA_real_, NA_integer_))
  R <- matrix(0, K - 1, K)
  for (i in 1:(K - 1)) { R[i, i] <- 1; R[i, i + 1] <- -1 }
  Rb <- R %*% b; RV <- R %*% V %*% t(R)
  sol <- tryCatch(solve(RV), error = function(e) NULL)
  if (is.null(sol)) return(c(NA_real_, NA_real_, K - 1L))
  st <- as.numeric(t(Rb) %*% sol %*% Rb)
  c(st, pchisq(st, K - 1, lower.tail = FALSE), K - 1L)
}

prep <- function(dat, H, brk, lab) {
  s <- copy(dat)
  cs <- unique(s[, .(city_id, coast, forest)])
  for (v in c("coast", "forest")) {
    mu <- mean(cs[[v]]); sg <- sd(cs[[v]]); set(s, j = v, value = (s[[v]] - mu) / sg)
  }
  s[, h  := get(H)]
  s[, D  := h * consol30][, G := h * coast][, F_ := h * forest]
  s[, hb := cut(h, breaks = brk, labels = lab)]
  stopifnot(!anyNA(s$hb))
  yrs <- sort(unique(s$year))
  for (tg in c("c","k","f")) {
    v <- c(c="consol30", k="coast", f="forest")[[tg]]
    for (y in yrs[-1]) set(s, j = sprintf("L%s_%d", tg, y),
                           value = s[[v]] * as.integer(s$year == y))
  }
  attr(s, "years") <- yrs
  attr(s, "levels") <- unlist(lapply(c("c","k","f"),
                                     function(tg) sprintf("L%s_%d", tg, yrs[-1])))
  s
}

# 恒等式分解（T22 と同一の FWL。by = "year" でも "hb" でも成立する）
decomp <- function(s, by, label, quiet = FALSE) {
  LEV <- attr(s, "levels")
  slopes <- c("h", "G", "F_")
  rhs_pool <- c("D", slopes, LEV, CTRL)
  mp <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                                 paste(rhs_pool, collapse = " + "))),
              s, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full"))
  dpool <- unname(coef(mp)["D"]); sepool <- unname(se(mp)["D"])

  rhs_sat <- c(sprintf("i(%s, D)", by), sprintf("i(%s, %s)", by, slopes), LEV, CTRL)
  ms <- suppressMessages(feols(
    as.formula(sprintf("log_yield ~ %s | city_id + year", paste(rhs_sat, collapse = " + "))),
    s, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full")))
  bh <- coef(ms)

  proj <- c("D", slopes, LEV, CTRL)
  M <- as.data.frame(demean(s[, ..proj], s[, .(city_id, year)]))
  Dtil <- as.numeric(residuals(lm(
    as.formula(paste("D ~", paste(c(slopes, LEV, CTRL), collapse = " + "), "- 1")), data = M)))
  ss <- sum(Dtil^2)

  gv <- as.character(s[[by]])
  wsum <- function(v) {
    dt <- data.table(g = gv, Dtil = Dtil, A = s[[v]])[, .(w = sum(Dtil * A) / ss), by = g]
    setNames(dt$w, dt$g)
  }
  iD <- idx_of(ms, by, "D")
  wD <- wsum("D")[iD$lev]; wD[is.na(wD)] <- 0
  bD <- bh[iD$idx]
  main <- sum(wD * bD)

  terms <- list()
  for (v in slopes) {
    iv <- idx_of(ms, by, v)
    wv <- wsum(v)[iv$lev]; wv[is.na(wv)] <- 0
    terms[[v]] <- list(w = unname(wv), b = bh[iv$idx], idx = iv$idx,
                       val = sum(wv * bh[iv$idx]))
  }
  tot <- main + sum(vapply(terms, function(z) z$val, numeric(1)))

  if (!quiet) {
    cat(sprintf("\n---- %s （飽和の軸: %s） ----\n", label, by))
    cat(sprintf("プール delta = %+.8f (SE %.8f, t %+.2f)\n", dpool, sepool, dpool / sepool))
    cat(sprintf("恒等式: 主項 %+.8f", main))
    for (v in names(terms)) cat(sprintf(" + 汚染(%s) %+.8f", v, terms[[v]]$val))
    cat(sprintf(" = %+.8f （差 %.2e、相対 %.2e）\n",
                tot, dpool - tot, (dpool - tot) / dpool))
    cat(sprintf("        主項 %+.1f%%", 100 * main / dpool))
    for (v in names(terms)) cat(sprintf(", 汚染(%s) %+.1f%%", v, 100 * terms[[v]]$val / dpool))
    cat(sprintf("\n        sum(w_D) = %.8f, 負の重み %d / %d\n",
                sum(wD), sum(wD < 0), length(wD)))
  }

  inf <- list()
  for (vl in c("cluster_city", sprintf("conley_%dkm", CONLEY))) {
    V <- if (vl == "cluster_city") vcov(ms) else
      tryCatch(suppressWarnings(vcov_conley(ms, lat = ~lat, lon = ~lon, cutoff = CONLEY,
                                            ssc = ssc(K.fixef = "full"))),
               error = function(e) NULL)
    if (is.null(V)) next
    Vd <- V[iD$idx, iD$idx, drop = FALSE]
    w <- wald_equal(bD, Vd)
    v_main <- as.numeric(t(wD) %*% Vd %*% wD)
    aw <- abs(wD) / sum(abs(wD))
    row <- data.table(
      spec = label, by = by, vcov = vl,
      delta_pool = dpool, se_pool = sepool, t_pool = dpool / sepool,
      beta_h = unname(coef(mp)["h"]), beta_h_t = unname(coef(mp)["h"] / se(mp)["h"]),
      beta_h_sd = unname(coef(mp)["h"]) * sd(s$h),
      sd_D = sd(s$D), effect_sd = dpool * sd(s$D),
      main = main, main_pct = 100 * main / dpool,
      se_main = sqrt(max(v_main, 0)), t_main = main / sqrt(max(v_main, 1e-300)),
      wald = w[1], wald_df = w[3], wald_p = w[2],
      n_neg_w = sum(wD < 0), n_lev = length(wD),
      hhi = sum(aw^2), top3_pct = 100 * sum(sort(aw, decreasing = TRUE)[1:min(3, length(aw))]),
      identity_err = dpool - tot, rel_err = (dpool - tot) / dpool)
    for (v in names(terms)) {
      vv <- as.numeric(t(terms[[v]]$w) %*%
                         V[terms[[v]]$idx, terms[[v]]$idx, drop = FALSE] %*% terms[[v]]$w)
      row[[paste0("contam_", v, "_pct")]] <- 100 * terms[[v]]$val / dpool
      row[[paste0("contam_", v, "_t")]] <- terms[[v]]$val / sqrt(max(vv, 1e-300))
    }
    if (!quiet) {
      cat(sprintf("    [%s] 主項 t %+.2f / 同質性 chi2(%d) = %.2f, p = %.4g",
                  vl, main / sqrt(max(v_main, 1e-300)), w[3], w[1], w[2]))
      if (by == "hb") cat("  ← 交差項が h について線形か")
      cat("\n")
    }
    inf[[vl]] <- row
  }

  nn <- data.table(g = gv)[, .(n = .N), by = g]
  hm <- data.table(g = gv, h = s$h)[, .(mean_h = mean(h)), by = g]
  per <- merge(merge(data.table(lev = iD$lev, w = unname(wD), coef = unname(bD)),
                     nn, by.x = "lev", by.y = "g", all.x = TRUE),
               hm, by.x = "lev", by.y = "g", all.x = TRUE)
  per[, `:=`(spec = label, by = by, contrib = w * coef, share = 100 * w * coef / dpool)]
  list(sum = rbindlist(inf, fill = TRUE), per = per, dpool = dpool)
}

# 比例性検定（T22 §PART3 と同一。水準シフト版・基底非依存）
proportionality <- function(s, label, binlab) {
  LEV <- attr(s, "levels")
  mb <- suppressMessages(feols(as.formula(paste(
    "log_yield ~ i(hb, ref='", binlab[1], "') + i(hb, consol30, ref='", binlab[1], "')",
    "+ i(hb, coast, ref='", binlab[1], "') + i(hb, forest, ref='", binlab[1], "') +",
    paste(c(LEV, CTRL), collapse = " + "), "| city_id + year", sep = "")),
    s, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full")))
  cf <- coef(mb); sd_ <- se(mb); V <- vcov(mb)
  bins <- binlab[-1]
  mh <- s[hb != binlab[1], .(mh = mean(h)), by = hb]
  mv <- mh$mh[match(bins, as.character(mh$hb))]
  # -------------------------------------------------------------------------
  # **参照ビンの平均 h を引く**（2026年12月14日の `/code-review medium` 所見1）。
  # 水準シフト式の係数は参照ビンとの差なので、緩和が h について線形なら
  #   coef_j ≈ delta * (m_j - m_0)
  # である。したがって1単位あたりの傾きは coef_j / (m_j - m_0) であって
  # coef_j / m_j ではない。**T22 は参照が厳密に h = 0 日なので m_0 = 0 で
  # 両者が一致していた**が、HDD26 系の最下位ビンは分位ビンなので m_0 > 0 で
  # ある（C 8.368・D 6.012）。m_j で割ると線形の下でも
  #   per_unit_j = delta * (1 - m_0/m_j)
  # が単調増加するので、**形が無くても単調増加と chi2 の過大が出る**。
  # m_0 = 0 のセル（A・B）では式が一致するので T22 の 17.35 は再現される。
  # -------------------------------------------------------------------------
  m0 <- s[hb == binlab[1], mean(h)]
  dv <- mv - m0
  stopifnot(!anyNA(mv), all(dv > 0))

  prof <- rbindlist(lapply(c("", ":consol30", ":coast", ":forest"), function(tg) {
    rbindlist(lapply(seq_along(bins), function(j) {
      k <- paste0("hb::", bins[j], tg)
      if (!k %in% names(cf)) return(NULL)
      data.table(spec = label, target = if (tg == "") "h_main" else sub("^:", "", tg),
                 bin = bins[j], mean_h = mv[j], ref_mean_h = m0, d_mean_h = dv[j],
                 coef = cf[k], se = sd_[k],
                 t = cf[k] / sd_[k], per_unit = cf[k] / dv[j])
    }))
  }))
  prop <- rbindlist(lapply(c("consol30", "coast", "forest"), function(tg) {
    ks <- paste0("hb::", bins, ":", tg); ii <- match(ks, names(cf))
    if (anyNA(ii)) return(NULL)
    K <- length(ii); R <- matrix(0, K - 1, length(cf))
    for (i in 1:(K - 1)) { R[i, ii[i]] <- 1 / dv[i]; R[i, ii[i + 1]] <- -1 / dv[i + 1] }
    Rb <- R %*% cf
    sol <- tryCatch(solve(R %*% V %*% t(R)), error = function(e) NULL)
    if (is.null(sol)) return(NULL)
    st <- as.numeric(t(Rb) %*% sol %*% Rb)

    # ---- 非棄却が「形が消えた」のか「精度が落ちた」のかを分ける（T6 の規律）----
    # 端点のコントラスト per_unit(最上位ビン) - per_unit(最下位ビン)。
    # 1 単位の意味は指標ごとに違うので**値は比較しない**。比較するのは
    #   (i) per_unit が h について単調増加か（＝形が残っているか）
    #   (ii) 端点コントラストの t（＝形が残っているなら精度の問題）
    # の2つである。
    pu <- cf[ii] / dv
    r2 <- numeric(length(cf)); r2[ii[K]] <- 1 / dv[K]; r2[ii[1]] <- -1 / dv[1]
    ep <- as.numeric(r2 %*% cf)
    ep_se <- sqrt(as.numeric(t(r2) %*% V %*% r2))
    data.table(spec = label, target = tg, chi2 = st, df = K - 1L,
               p = pchisq(st, K - 1, lower.tail = FALSE), ref_mean_h = m0,
               monotone = all(diff(pu) > 0), sign_flip = any(pu < 0) && any(pu > 0),
               endpoint = ep, endpoint_se = ep_se, endpoint_t = ep / ep_se)
  }))
  list(prof = prof, prop = prop)
}

# =============================================================================
# PART 0  曝露そのものの比較（回帰の前に）
# =============================================================================
cat("\n==================== PART 0: 曝露の 2x2 ====================\n")
EX <- rbindlist(lapply(CELLS, function(z) {
  x <- dc[[z$tag]]
  data.table(spec = z$lab, window = z$win, index = z$idx,
             mean = mean(x), sd = sd(x), median = as.numeric(median(x)),
             zero_pct = 100 * mean(x == 0), max = max(x),
             corr_heat = cor(x, dc[[HEAT]]))
}))
print(EX[, .(spec, mean = round(mean, 3), sd = round(sd, 3), median = round(median, 2),
             zero_pct = round(zero_pct, 1), max = round(max, 2),
             corr_heat = round(corr_heat, 4))], row.names = FALSE)
save(EX, "t37_exposure")
cat("\nゼロ率が HD35 系と HDD26 系でひと桁違うことが、本タスクの検定力の源である\n")
cat("（S1 §2.3 の「ゼロ過剰は研究者が回しているダイヤル」）。\n")

# =============================================================================
# PART 1-3  セルごとに回す
# =============================================================================
S <- list(); P <- list(); PROF <- list(); PROP <- list(); BINS <- list()
for (z in CELLS) {
  cat(sprintf("\n\n============================================================\n"))
  cat(sprintf(" %s   heat = %s\n", z$lab, z$tag))
  cat(sprintf("============================================================\n"))
  bk <- brk_for(z$fam, dc[[z$tag]])
  cat(sprintf("用量ビン境界: %s\n",
              paste(sprintf("%.4g", bk[is.finite(bk)]), collapse = " / ")))
  s <- prep(dc, z$tag, bk, LAB)
  BINS[[z$tag]] <- s[, .(n = .N, share_pct = 100 * .N / nrow(s),
                         mean_h = mean(h), min_h = min(h), max_h = max(h)),
                     by = hb][order(hb)][, spec := z$lab][]
  print(BINS[[z$tag]][, .(hb, n, share_pct = round(share_pct, 2),
                          mean_h = round(mean_h, 3))], row.names = FALSE)

  for (by in c("year", "hb")) {
    r <- decomp(s, by, z$lab)
    S[[paste(z$tag, by)]] <- r$sum
    P[[paste(z$tag, by)]] <- r$per
  }
  pr <- proportionality(s, z$lab, LAB)
  PROF[[z$tag]] <- pr$prof; PROP[[z$tag]] <- pr$prop
  cat("\n比例性検定（係数/平均h が全ビンで等しい = h について線形）:\n")
  print(pr$prop[, .(target, chi2 = round(chi2, 2), df, p = signif(p, 4))], row.names = FALSE)
}
S <- rbindlist(S, fill = TRUE); P <- rbindlist(P, fill = TRUE)
PROF <- rbindlist(PROF); PROP <- rbindlist(PROP); BINS <- rbindlist(BINS)
save(S, "t37_summary"); save(P, "t37_by_level")
save(PROF, "t37_bin_profile"); save(PROP, "t37_proportionality"); save(BINS, "t37_bins")

# =============================================================================
# まとめ表
# =============================================================================
cat("\n\n==================== まとめ：年軸 ====================\n")
cat("（スケールが違うので delta ではなく effect_sd = delta * sd(D) で比べる）\n\n")
YS <- S[by == "year" & vcov == "cluster_city"]
print(YS[, .(spec, n_lev, delta = signif(delta_pool, 4), t = round(t_pool, 2),
             effect_sd = round(effect_sd, 6), main_pct = round(main_pct, 1),
             c_h = round(contam_h_pct, 1), c_G = round(contam_G_pct, 1),
             c_F = round(contam_F__pct, 1))], row.names = FALSE)
cat("\n題材側のアンカー（§4.6）：heat の主効果はどの指標でも負か\n")
print(YS[, .(spec, beta_h = signif(beta_h, 4), t = round(beta_h_t, 2),
             per_sd = round(beta_h_sd, 5))], row.names = FALSE)
cat("\n")
print(YS[, .(spec, n_neg_w, hhi = round(hhi, 4), top3 = round(top3_pct, 1),
             chi2 = round(wald, 2), p_homo = signif(wald_p, 3))], row.names = FALSE)

o10 <- P[by == "year" & lev == "2010", .(spec, omega_2010 = w, delta_2010 = coef,
                                         share_2010 = share)]
cat("\n2010年（重みの集中の指標）:\n")
print(o10[, .(spec, omega_2010 = round(omega_2010, 4),
              delta_2010 = signif(delta_2010, 4),
              share_2010 = round(share_2010, 1))], row.names = FALSE)

cat("\n==================== まとめ：用量ビン軸 ====================\n")
cat("**この表の chi2・main_pct・n_neg_w を指標族をまたいで読まない**（レビュー所見6）。\n")
cat("HD35 系は b0 で h = 0 なので D = h*consol30 が恒等的にゼロになり、fixest が\n")
cat("`hb::b0:D` を落とす（n_lev 4、df 3）。HDD26 系は最下位ビンが分位ビンで h > 0 な\n")
cat("ので5水準すべて識別される（n_lev 5、df 4）。**落ちた水準の重みはゼロなので恒等式\n")
cat("は閉じるが、比べているのは別の次元の対象である。** 指標族をまたいで比べてよいのは\n")
cat("下の比例性検定の方で、そちらは参照ビンを落とすので df はどのセルも 3 である。\n\n")
HS <- S[by == "hb" & vcov == "cluster_city"]
print(HS[, .(spec, n_lev, main_pct = round(main_pct, 1), n_neg_w,
             chi2 = round(wald, 2), df = wald_df, p_homo = signif(wald_p, 3))],
      row.names = FALSE)
cat("\n比例性検定（consol30 = RQ1 の本体）:\n")
print(PROP[target == "consol30", .(spec, chi2 = round(chi2, 2), df, p = signif(p, 4))],
      row.names = FALSE)

cat("\n非棄却の読み分け（形が消えたのか精度が落ちたのか。T6 の規律）:\n")
cat("※ per_unit = coef_b / (平均h_b − 参照ビンの平均h)。**参照ビンの平均h を引く**のが\n")
cat("  肝で、引かないと m_0 > 0 のセル（C・D）では線形でも単調増加が出る（所見1）。\n")
cat("※ 1単位の意味が指標で違うので endpoint の**値は比較しない**。見るのは\n")
cat("  monotone（per_unit が h について単調増加か）と t である。\n")
print(PROP[target == "consol30",
           .(spec, ref_mean_h = round(ref_mean_h, 3), monotone, sign_flip,
             endpoint = signif(endpoint, 3),
             se = signif(endpoint_se, 3), t = round(endpoint_t, 2))], row.names = FALSE)

# =============================================================================
# 検算
# =============================================================================
cat("\n\n==================== 検算1：恒等式 ====================\n")
cat(sprintf("相対残差の最大 = %.2e（%d セル = 4指標 × 2軸 × %d vcov）\n",
            max(abs(S$rel_err)), nrow(S), uniqueN(S$vcov)))
stopifnot(max(abs(S$rel_err)) < 1e-6)
cat("→ **どの指標でも恒等式は閉じる。** 分解は曝露指標の選択に依存しない。\n")

cat("\n==================== 検算2：本番値の再現 ====================\n")
cat("共通標本ではなく `obs_HD35` 自身の標本で確かめる（宣言4）。\n")
v_own <- c(CMN, HEAT)
d_own <- d0[complete.cases(d0[, ..v_own])]
cat(sprintf("本番の推定標本: %d 行（共通標本 %d 行）\n", nrow(d_own), nrow(dc)))
s_own <- prep(d_own, HEAT, BRK, LAB)
r_own <- decomp(s_own, "year", "検算2: 本番標本の obs_HD35", quiet = TRUE)
cat(sprintf("プール delta = %+.11f（公表 %+.11f、差 %.2e）\n",
            r_own$dpool, PUB_DELTA, r_own$dpool - PUB_DELTA))
stopifnot(abs(r_own$dpool - PUB_DELTA) < 1e-10)
w10 <- r_own$per[lev == "2010", w]
cat(sprintf("omega_2010 = %.6f（T18 は %.6f、差 %.2e）\n",
            w10, PUB_OMEGA_2010, w10 - PUB_OMEGA_2010))
stopifnot(abs(w10 - PUB_OMEGA_2010) < 1e-5)
if (!is.na(T18)) {
  t18 <- fread(T18, encoding = "UTF-8")
  t18 <- t18[grepl("^3\\.", spec), .(year = as.character(year),
                                     omega_t18 = omega, delta_t18 = delta)]
  j <- merge(r_own$per[by == "year", .(year = lev, w, coef)], t18, by = "year")
  cat(sprintf("T18 との突合（%d 年）: omega 最大差 %.2e、delta 最大差 %.2e\n",
              nrow(j), max(abs(j$w - j$omega_t18)), max(abs(j$coef - j$delta_t18))))
  stopifnot(nrow(j) == 24, max(abs(j$w - j$omega_t18)) < 1e-10)
}
cat("→ 同じコードが本番の数値を再現する。指標の差はスペックの差でコードの差ではない。\n")

cat("\n==================== 検算3：c20_HDD26 は MET26 か ====================\n")
cat(sprintf("c20_n_days の一意値: %s（全 %d 行）\n",
            paste(sort(unique(dc$c20_n_days)), collapse = ","), nrow(dc)))
stopifnot(all(dc$c20_n_days == 20))
# 度日は窓長 × (窓平均 - 26) を Jensen の向きで上から押さえない。恒等式ではなく
# 整合性だけ見る：窓平均が 26 を超える行では HDD26 > 0 でなければならない。
bad <- dc[c20_T_rip > 26 & c20_HDD26 <= 0, .N]
cat(sprintf("c20_T_rip > 26 なのに c20_HDD26 <= 0 の行: %d\n", bad))
stopifnot(bad == 0)
# ---- Jensen の不等式による**行ごと**の下界（レビュー所見3 で貼り替えた）----
# max(.,0) は凸なので sum_d max(T_d - 26, 0) >= n * max(mean(T) - 26, 0)。
# 旧版は「20*(max TMP_mea - 26)」と書きながら c20_Tmax_rip（日最高の窓平均）を
# 使い、しかも全体最大どうしを比べていたので 76.57 <= 210.65 となり**どんな
# 破損でも落ちない検算**だった。行ごとの不等式に替える。
lb <- 20 * pmax(dc$c20_T_rip - 26, 0)
viol <- sum(dc$c20_HDD26 < lb - 1e-9)
cat(sprintf("行ごとの下界 20*max(c20_T_rip-26,0) を下回る行: %d / %d（最大の不足 %.3e）\n",
            viol, nrow(dc), max(lb - dc$c20_HDD26)))
stopifnot(viol == 0)
cat(sprintf("c20_HDD26 の範囲: [%.3f, %.3f]、下界が正の行 %d 行で等号からの余裕は中位 %.3f\n",
            min(dc$c20_HDD26), max(dc$c20_HDD26), sum(lb > 0),
            median((dc$c20_HDD26 - lb)[lb > 0])))
cat("→ 窓長は全行ちょうど20日、定義は `06phenology_heat.py:63,238`\n")
cat("  （RIPEN_DAYS = 20、max(TMP_mea - 26, 0) の窓内総和）＝ MET26 と同一。\n")

cat("\n==================== 検算4：ビンの幾何が揃っているか ====================\n")
print(dcast(BINS, hb ~ spec, value.var = "share_pct")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)], row.names = FALSE)
sh <- dcast(BINS, hb ~ spec, value.var = "share_pct")
num <- as.matrix(sh[, -1])
cat(sprintf("\nビン別シェアの最大乖離（本番セルとの差、%%pt）= %.2f\n",
            max(abs(num - num[, 1]))))
# ---- 揃っているのは C・D だけである（レビュー所見2）----
# 旧版は 4.95%pt を印字したうえで「標本の幾何は揃えてある」と無条件に書いていた。
# 宣言3 では HD35 系が事前宣言 BRK のままなので、**B は構成上も事実としても
# 揃っていない**。しかも **B は揃えようがない** —— b0 を 37.13% にしたくても
# c20_HD35 は 42.08% の行がちょうど 0 なので、どの切れ目も同点を割れない。
lab_A <- CELLS[[1]]$lab; lab_C <- CELLS[[3]]$lab; lab_D <- CELLS[[4]]$lab
dev_CD <- max(abs(cbind(sh[[lab_C]], sh[[lab_D]]) - sh[[lab_A]]))
dev_B  <- max(abs(sh[[CELLS[[2]]$lab]] - sh[[lab_A]]))
cat(sprintf("  うち C・D（分位で揃えた側）の乖離 = %.2e、B（事前宣言 BRK）= %.2f\n",
            dev_CD, dev_B))
stopifnot(dev_CD < 1e-9)
cat(sprintf("  B のゼロ率は %.2f%% で、c20_HD35 がちょうど 0 の行の割合そのもの。\n",
            100 * mean(dc$c20_HD35 == 0)))
cat("→ **揃っているのは C・D だけである。** 指標の軸（A 対 C、B 対 D）の比較は\n")
cat("  幾何が完全一致しているが、**窓の軸（A 対 B）の比例性 chi2 の差 17.35 対 6.65\n")
cat("  にはビンの幾何の差が混ざっている。** だから窓の軸の結論（形が残るか）は\n")
cat("  chi2 ではなく **単調性と端点コントラスト**で述べる —— そちらはビン境界では\n")
cat("  なく per_unit の並びを見るので、シェアのずれに直接は依存しない。\n")
cat("  なお **何を 1 単位と呼ぶかは指標で違う**ので per_unit や endpoint の水準は\n")
cat("  比較しない。比較するのは単調性・符号反転・t である。\n")

cat("\n=============================================================\n")
cat(" 完了。出力: research/model/output/t37_*.csv\n")
cat("=============================================================\n")
sink(); close(con)
