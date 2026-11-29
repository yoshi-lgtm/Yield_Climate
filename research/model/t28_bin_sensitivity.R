# =============================================================================
# T28: 用量ビンの切り方の感応性 —— T22 の看板と T27 の結論は切り方に頑健か
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t28_bin_sensitivity.R
#
# 入力 : research/model/kanto_panel_2000_2023.csv
#        results/city_coastdist.csv / city_forest.csv
# 出力 : research/model/output/t28_*.csv と標準出力
#
# -----------------------------------------------------------------------------
# 何を埋める穴か
# -----------------------------------------------------------------------------
# `261102_outline.md` §7.3 と §11、`261109_dose_dependence_T22.md` §5 が
# 「用量ビンの区切りの感応性（事前固定の原則は守りつつ2通り程度）」を残件に
# している。T27 §3.2 は「節点を動かす感応性は用量ビンの切り方の感応性と
# 一体でやる」と指定した。本タスクはその両方を一度に埋める。
#
# **なぜ要るか。** T22 の看板「報告値の重みの 97% が標本の 7.6%（HD35 11日+ の
# 350観測）に乗っている」は、**最上位ビンがどこから始まるかに力学的に紐づいて
# いる**。切れ目を 11 から 15 に動かせば最上位ビンは 159観測（3.5%）になる。
# 「97% が 7.6% に乗る」が切り方の産物なのか、データの性質なのかを分けないと、
# 主結果を数値で引用できない。
#
# -----------------------------------------------------------------------------
# 事前登録（**左辺を見る前に確定した。2026年11月29日**）
# -----------------------------------------------------------------------------
# 切り方3通り。**統計量で動かさない。** A は T22・T23・T27 と同一の現行。
#   A 現行   0 / 1-2 / 3-5 / 6-10 / 11+       正のビン4本
#   B 粗い   0 / 1-5 / 6+                     正のビン2本 … **粒度の検定**
#   D ずらし 0 / 1-3 / 4-7 / 8-14 / 15+       正のビン4本 … **境界位置の検定**
# B と D を選んだ理由：B は正のビンを2本に潰して最上位ビンを 835観測（18.2%）に
# 広げるので「集中は粒度の産物か」を、D はビン数を4本に保ったまま全部の境界を
# ずらすので「集中は境界の位置の産物か」を切り分ける。**D は自由度が T22 と同じ
# chi2(3) なので、同質性検定を 17.7 と直接比較できる。**
#
# 節点は **BRK から機械的に決まる**（outline §7.3 が「節点はビンの切れ目に
# 合わせる」と指定しているため、選択の余地がない）：
#   KNOT = BRK の内側の切れ目 + 1   （現行 2/5/10 -> 3/6/11 と同じ規則）
#   A -> 3/6/11      B -> 6      D -> 4/8/15
# ビンのラベルも BRK から生成する（T27 所見5：リテラルにすると切り方を変えた
# ときに保存 CSV のラベルだけが黙って古くなる）。
#
# Delta = 3、Q は3種類（Q_hist / Q_2010 / Q_top5）。T22・T23・T27 と同一。
#
# -----------------------------------------------------------------------------
# 出すもの
# -----------------------------------------------------------------------------
#   PART 1  3つの切り方のビン別観測数（切り方が何を動かすかの素材）
#   PART 2  用量軸の恒等式分解（**T22 の看板**）: w_b, delta_b, 寄与, プール値比
#   PART 3  同質性 Wald（交差項が h について線形か）
#   PART 4  theta_Q(3) と3項分解（ビン版・スプライン版）
#   PART 5  検算（**落ちうるものと、恒等式から自動なものを区別して書く**）
#   PART 6  看板は生き残るか（**結論はすべて数値から導出する。ハードコードしない**）
#
# T27 の `/code-review` の教訓を最初から入れてある：
#   - 検算は「2経路が一致するか」ではなく「一方だけ壊れたら落ちるか」で設計する
#     -> 独立経路は fixest の coef/vcov から組み直す（PART 5 の検算D）
#   - 恒等式から自動に成り立つ等式を検算と呼ばない -> sum_b w_b = 1 は明示的に
#     「分割なので自動」と書く
#   - 結論の帰属をハードコードしない -> PART 6 はすべて計算結果から文を作る
#   - 修飾変数の評価点を書く -> PART 2 の delta_b は c の値に依らない（交差係数
#     そのもの）が、勾配を出すときは標本平均を併記する
# =============================================================================

suppressMessages({
  library(fixest)
  library(data.table)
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

CTRL   <- c("GSR_78", "APCP_78")
HEAT   <- "obs_HD35"
DELTAS <- c(1, 3, 6)
DMAIN  <- 3
NTOP   <- 5

# ----- 事前登録した切り方（統計量で動かさない）-------------------------------
SCH <- list(
  A = list(brk = c(-1, 0, 2, 5, 10, Inf), nm = "A 現行"),
  B = list(brk = c(-1, 0, 5, Inf),        nm = "B 粗い"),
  D = list(brk = c(-1, 0, 3, 7, 14, Inf), nm = "D ずらし")
)
SKEY <- names(SCH)
BASE <- "A"                              # T22・T23・T27 と同一の切り方

# BRK -> 節点（内側の切れ目 + 1）。outline §7.3 の指定で選択の余地はない。
knot_of <- function(brk) brk[3:(length(brk) - 1)] + 1
# BRK -> ビンのラベル（h は非負整数なので (lo, hi] は整数区間 [lo+1, hi]）
blab_of <- function(brk) {
  lo <- brk[-length(brk)] + 1; hi <- brk[-1]
  vapply(seq_along(lo), function(j) {
    if (is.infinite(hi[j]))   sprintf("b%gp",   lo[j])
    else if (lo[j] == hi[j])  sprintf("b%g",    lo[j])
    else                      sprintf("b%g_%g", lo[j], hi[j])
  }, "")
}
# BRK -> 人が読む区間名
bpretty_of <- function(brk) {
  lo <- brk[-length(brk)] + 1; hi <- brk[-1]
  vapply(seq_along(lo), function(j) {
    if (is.infinite(hi[j]))   sprintf("%g日+",   lo[j])
    else if (lo[j] == hi[j])  sprintf("%g日",    lo[j])
    else                      sprintf("%g–%g日", lo[j], hi[j])
  }, "")
}
for (k in SKEY) {
  SCH[[k]]$knot  <- knot_of(SCH[[k]]$brk)
  SCH[[k]]$blab  <- blab_of(SCH[[k]]$brk)
  SCH[[k]]$bpre  <- bpretty_of(SCH[[k]]$brk)
  SCH[[k]]$label <- sprintf("%s %s", SCH[[k]]$nm,
                            paste(SCH[[k]]$bpre, collapse = " / "))
}

sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }
pct <- function(x, k = 3) sprintf(paste0("%+.", k, "f%%"), 100 * x)
hr  <- function(t) cat("\n", strrep("=", 78), "\n", t, "\n", strrep("=", 78), "\n", sep = "")

# =============================================================================
# 1. 標本（T20–T27 と同一の作り方）
# =============================================================================
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CD, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d <- merge(d, fread(FR, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")
cs <- unique(d[, .(city_id, coast, forest)])
for (v in c("coast", "forest")) {
  mu <- mean(cs[[v]]); sdv <- sd(cs[[v]])     # `sg` と名前を衝突させない（T27 所見6）
  set(d, j = v, value = (d[[v]] - mu) / sdv)
}
vv <- c("log_yield", HEAT, "consol30", "coast", "forest", CTRL, "city_id", "year")
s  <- d[complete.cases(d[, ..vv])]
s[, h := get(HEAT)]
s[, `:=`(D = h * consol30, G = h * coast, F_ = h * forest,
         h2 = h^2, D2 = h^2 * consol30, G2 = h^2 * coast, F2 = h^2 * forest)]
s[, gkey := as.character(year)]
keys <- sort(unique(s$gkey)); K <- length(keys)
N <- nrow(s); G <- uniqueN(s$city_id); K_FE <- G + K - 1
cl <- as.integer(factor(s$city_id))

lv <- character(0)
for (v in c("consol30", "coast", "forest")) for (k in keys[-1]) {
  n <- sprintf("L%s_%s", v, k); set(s, j = n, value = s[[v]] * as.integer(s$gkey == k))
  lv <- c(lv, n)
}
satnm <- function(v) paste0("S_", v, "_", keys)
for (v in c("h", "D", "G", "F_")) for (j in seq_len(K))
  set(s, j = paste0("S_", v, "_", keys[j]), value = s[[v]] * as.integer(s$gkey == keys[j]))

MULT <- list(rep(1, N), s$consol30, s$coast, s$forest)
TAGS <- c("", "c", "k", "f")
MBAR <- c(c = mean(s$consol30), k = mean(s$coast), f = mean(s$forest))

hr("1. 標本と事前登録した3つの切り方")
cat(sprintf("標本 %d行 / %d市町村 / %d年。HD35 平均 %.3f 日、中央値 %.0f、最大 %d、ゼロ率 %.1f%%\n",
            N, G, K, mean(s$h), median(s$h), max(s$h), 100 * mean(s$h == 0)))
cat(sprintf("修飾変数の標本平均：consol30 %.4f、coast %.4f、forest %.4f\n",
            MBAR[["c"]], MBAR[["k"]], MBAR[["f"]]))
cat("**切り方は事前登録。統計量で動かしていない**（outline §7.3・§11、T22 §5）。\n")
cat("**節点は BRK の内側の切れ目 +1 で機械的に決まる**（§7.3 が「ビンの切れ目に合わせる」と指定）。\n\n")

seginfo <- rbindlist(lapply(SKEY, function(k) {
  sc <- SCH[[k]]; hb <- cut(s$h, breaks = sc$brk, labels = sc$blab)
  rbindlist(lapply(seq_along(sc$blab), function(j) {
    i <- as.character(hb) == sc$blab[j]
    data.table(切り方 = k, ビン = sc$blab[j], 区間 = sc$bpre[j], n = sum(i),
               標本比 = mean(i), 市町村数 = uniqueN(s$city_id[i]),
               年数 = uniqueN(s$gkey[i]), 平均h = mean(s$h[i]))
  }))
}))
for (k in SKEY) {
  sc <- SCH[[k]]
  cat(sprintf("--- %s （節点 %s 日）---\n", sc$label, paste(sc$knot, collapse = "/")))
  print(seginfo[切り方 == k, .(区間, n, 標本比 = sprintf("%.1f%%", 100 * 標本比),
                               市町村数, 年数, 平均h = round(平均h, 2))], row.names = FALSE)
  cat("\n")
}
sv(seginfo, "t28_bins")

# =============================================================================
# 2. 切り方ごとの設計行列（ビン用量反応・スプライン・用量軸飽和）
# =============================================================================
# 列は切り方キーで前置きして衝突を避ける。`s` に足した列は後段の feols（検算D）
# でも使う。
for (k in SKEY) {
  sc <- SCH[[k]]
  hbv <- as.character(cut(s$h, breaks = sc$brk, labels = sc$blab))
  # (i) ビン用量反応（T23・T27 と同じ作り。b0 を参照カテゴリに落とす）
  bnz <- sc$blab[-1]
  for (ti in seq_along(TAGS)) for (b in bnz)
    set(s, j = sprintf("%s_B%s_%s", k, TAGS[ti], b),
        value = MULT[[ti]] * as.integer(hbv == b))
  # (ii) 区分線形スプライン（節点は BRK から機械的に）
  spl <- c("sp1", sprintf("sp%d", seq_along(sc$knot) + 1))
  set(s, j = sprintf("%s_sp1", k), value = s$h)
  for (m in seq_along(sc$knot))
    set(s, j = sprintf("%s_sp%d", k, m + 1), value = pmax(s$h - sc$knot[m], 0))
  for (ti in seq_along(TAGS)) if (TAGS[ti] != "") for (v in spl)
    set(s, j = sprintf("%s_%s%s", k, TAGS[ti], v),
        value = MULT[[ti]] * s[[sprintf("%s_%s", k, v)]])
  # (iii) 用量軸飽和（**T22 の形**：i(hb, D) = D * 1[bin]。D の分割になる）
  #       h=0 のビンでは D = h*c = 0 なので列が恒等的にゼロ。落とす。
  bdose <- character(0)
  for (b in sc$blab) {
    ind <- as.integer(hbv == b)
    cols <- c(D = "SD", h = "Sh", G = "SG", F_ = "SF")
    nz <- sum(abs(s$D * ind)) > 0
    if (!nz) next
    for (vv2 in names(cols))
      set(s, j = sprintf("%s_%s_%s", k, cols[[vv2]], b), value = s[[vv2]] * ind)
    bdose <- c(bdose, b)
  }
  SCH[[k]]$spl   <- spl
  SCH[[k]]$bnz   <- bnz
  SCH[[k]]$bdose <- bdose
  SCH[[k]]$Rbin  <- c(unlist(lapply(TAGS, function(t2) sprintf("%s_B%s_%s", k, t2, bnz))),
                      lv, CTRL)
  SCH[[k]]$Rspl  <- c(sprintf("%s_%s", k, spl),
                      unlist(lapply(c("c", "k", "f"),
                                    function(t2) sprintf("%s_%s%s", k, t2, spl))),
                      lv, CTRL)
  SCH[[k]]$Rdose <- c(sprintf("%s_SD_%s", k, bdose), sprintf("%s_Sh_%s", k, bdose),
                      sprintf("%s_SG_%s", k, bdose), sprintf("%s_SF_%s", k, bdose),
                      lv, CTRL)
}

R_pool <- c("h", "D", "G", "F_", lv, CTRL)
R_year <- c(satnm("h"), satnm("D"), satnm("G"), satnm("F_"), lv, CTRL)
R_quad <- c("h", "h2", "D", "D2", "G", "G2", "F_", "F2", lv, CTRL)

ffe <- function(r) as.formula(sprintf("log_yield ~ %s | city_id + year",
                                      paste(sprintf("`%s`", r), collapse = " + ")))
fitf <- function(r) feols(ffe(r), s, cluster = ~city_id, fixef.rm = "none",
                          ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE)

# 切り方に依らない3本（**これが切り方を変えても動かないことが PART 5 の検算B**）
MOD0 <- list(pool = fitf(R_pool), year = fitf(R_year), quad = fitf(R_quad))
MODB <- lapply(SKEY, function(k) fitf(SCH[[k]]$Rbin)); names(MODB) <- SKEY
MODS <- lapply(SKEY, function(k) fitf(SCH[[k]]$Rspl)); names(MODS) <- SKEY
MODD <- lapply(SKEY, function(k) fitf(SCH[[k]]$Rdose)); names(MODD) <- SKEY

# ----- 非中心化（FWL）-------------------------------------------------------
allv <- unique(c("log_yield", R_pool, R_year, R_quad,
                 unlist(lapply(SKEY, function(k)
                   c(SCH[[k]]$Rbin, SCH[[k]]$Rspl, SCH[[k]]$Rdose)))))
MM <- as.matrix(demean(s[, ..allv], s[, .(city_id, year)], tol = 1e-10, iter = 10000))
Yt <- MM[, "log_yield"]

mkSP <- function(R) {
  Xt <- MM[, R, drop = FALSE]
  q  <- qr(Xt); b <- qr.coef(q, Yt); e <- qr.resid(q, Yt); kj <- ncol(Xt)
  # qr.coef / qr.resid は pivot を見るが qr.R は見ない（T23 所見11）
  stopifnot(q$rank == kj, identical(q$pivot, seq_len(kj)))
  list(X = Xt, b = b, e = e, k = kj,
       ssc = (N - 1) / (N - kj - K_FE) * G / (G - 1),
       Rinv = chol2inv(qr.R(q)), Sg = rowsum(Xt * e, cl))
}

# =============================================================================
# 3. 用量軸の恒等式分解（T22 の看板）
# =============================================================================
hr("2. 用量軸の恒等式分解（T22 の看板）：重みは切り方に頑健か")
# Dtil は D を「D 以外のプール回帰子」に射影した残差。**切り方に依らない。**
Dt   <- MM[, "D"]
Zt   <- MM[, setdiff(R_pool, "D"), drop = FALSE]
qz   <- qr(Zt); stopifnot(qz$rank == ncol(Zt))
Dtil <- qr.resid(qz, Dt)
den  <- sum(Dtil^2)
dpool <- sum(Dtil * Yt) / den
stopifnot(abs(dpool - coef(MOD0$pool)["D"]) < 1e-10)
cat(sprintf("プール delta = %+.7f（se %.7f、t %+.2f）。**切り方に依らず不変。**\n",
            dpool, unname(se(MOD0$pool)["D"]), dpool / unname(se(MOD0$pool)["D"])))
cat("Dtil は D 以外のプール回帰子への射影残差なので、これも切り方に依らない。\n")

SPD <- lapply(SKEY, function(k) mkSP(SCH[[k]]$Rdose)); names(SPD) <- SKEY
WTAB <- list(); IDTAB <- list()
for (k in SKEY) {
  sc <- SCH[[k]]; sp <- SPD[[k]]
  w_of <- function(pre) vapply(sprintf("%s_%s_%s", k, pre, sc$bdose),
                               function(v) sum(Dtil * MM[, v]) / den, 0)
  wD <- w_of("SD"); bD <- sp$b[sprintf("%s_SD_%s", k, sc$bdose)]
  # se(delta_b) は飽和式の二次形式から（積み上げ影響関数）
  qf <- function(a) { z <- drop(sp$Rinv %*% a); sp$ssc * sum((sp$Sg %*% z)^2) }
  se_b <- vapply(sprintf("%s_SD_%s", k, sc$bdose), function(v) {
    a <- as.numeric(sc$Rdose == v); stopifnot(sum(a) == 1); sqrt(qf(a)) }, 0)
  nb <- seginfo[切り方 == k][match(sc$bdose, ビン)]
  wt <- data.table(切り方 = k, ビン = sc$bdose, 区間 = nb$区間, n = nb$n,
                   標本比 = nb$標本比, 平均h = nb$平均h,
                   w = unname(wD), delta_b = unname(bD), se_b = unname(se_b),
                   t_b = unname(bD / se_b))
  wt[, 寄与 := w * delta_b][, プール値比 := 寄与 / dpool]
  WTAB[[k]] <- wt
  # 汚染項
  cont <- rbindlist(lapply(c(h = "Sh", coast = "SG", forest = "SF"), function(pre) {
    wv <- w_of(pre); bv <- sp$b[sprintf("%s_%s_%s", k, pre, sc$bdose)]
    data.table(成分 = pre, 値 = sum(wv * bv))
  }), idcol = "名前")
  main <- sum(wt$寄与)
  tot  <- main + sum(cont$値)
  IDTAB[[k]] <- rbind(
    data.table(切り方 = k, 項目 = "主項（整備率）", 値 = main, プール値比 = main / dpool),
    data.table(切り方 = k, 項目 = paste0("汚染_", cont$名前), 値 = cont$値,
               プール値比 = cont$値 / dpool),
    data.table(切り方 = k, 項目 = "合計", 値 = tot, プール値比 = tot / dpool),
    data.table(切り方 = k, 項目 = "delta_pool", 値 = dpool, プール値比 = 1),
    data.table(切り方 = k, 項目 = "恒等式の誤差", 値 = abs(tot - dpool), プール値比 = NA_real_))
  cat(sprintf("\n--- %s （正のビン %d本、節点 %s 日）---\n",
              sc$label, length(sc$bdose), paste(sc$knot, collapse = "/")))
  print(wt[, .(区間, n, 標本比 = sprintf("%.1f%%", 100 * 標本比), 平均h = round(平均h, 2),
               w = round(w, 4), delta_b = round(delta_b, 6), t = round(t_b, 2),
               寄与 = round(寄与, 7), プール値比 = sprintf("%+.1f%%", 100 * プール値比))],
        row.names = FALSE)
  cat(sprintf("  主項 %+.7f（%+.1f%%）", main, 100 * main / dpool))
  for (j in seq_len(nrow(cont)))
    cat(sprintf(" + 汚染_%s %+.7f（%+.1f%%）", cont$名前[j], cont$値[j],
                100 * cont$値[j] / dpool))
  cat(sprintf("\n  合計 %+.7f 対 delta_pool %+.7f（**恒等式の誤差 %.1e**）\n",
              tot, dpool, abs(tot - dpool)))
  cat(sprintf("  sum_b w_b = %.10f（**D = sum_b 1[b]D の分割なので 1 になるのは自動。検算ではない**）\n",
              sum(wt$w)))
  cat(sprintf("  w < 0 のビン %d / %d本。最大の w は %s（w %+.4f、標本比 %.1f%%）\n",
              sum(wt$w < 0), nrow(wt), wt$区間[which.max(wt$w)],
              max(wt$w), 100 * wt$標本比[which.max(wt$w)]))
  stopifnot(abs(tot - dpool) < 1e-9, abs(sum(wt$w) - 1) < 1e-9)
}
WT <- rbindlist(WTAB); ID <- rbindlist(IDTAB)
cat("\n")
sv(WT, "t28_weights"); sv(ID, "t28_identity")

# =============================================================================
# 4. 同質性 Wald（交差項が h について線形か）
# =============================================================================
hr("3. 同質性 Wald：delta_b が全ビンで等しい（＝交差項が h について線形）")
# T22 §2.3 と同じ検定。切り方を変えると自由度が変わる（正のビン数 - 1）。
wald_eq <- function(m, nms) {
  b <- coef(m); V <- vcov(m); stopifnot(all(nms %in% names(b)))
  Kq <- length(nms)
  if (Kq < 2) return(data.table(自由度 = NA_integer_, chi2 = NA_real_, p_chi2 = NA_real_,
                                F値 = NA_real_, p_F = NA_real_))
  R <- matrix(0, Kq - 1, length(b))
  for (j in 1:(Kq - 1)) { R[j, match(nms[j], names(b))] <- 1
                          R[j, match(nms[j + 1], names(b))] <- -1 }
  Rb <- R %*% b; c2 <- drop(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb)
  dfj <- Kq - 1
  data.table(自由度 = dfj, chi2 = c2, p_chi2 = pchisq(c2, dfj, lower.tail = FALSE),
             F値 = c2 / dfj, p_F = pf(c2 / dfj, dfj, G - 1, lower.tail = FALSE))
}
WD <- rbindlist(lapply(SKEY, function(k) {
  sc <- SCH[[k]]
  cbind(切り方 = k, 区間 = sc$label, 正のビン数 = length(sc$bdose),
        wald_eq(MODD[[k]], sprintf("%s_SD_%s", k, sc$bdose)))
}))
WD[, 判定 := ifelse(is.na(p_F), "検定不能", ifelse(p_F < 0.05, "**棄却**", "棄却されない"))]
print(WD[, .(切り方, 正のビン数, 自由度, chi2 = round(chi2, 2), p_chi2 = round(p_chi2, 5),
             F値 = round(F値, 2), p_F = round(p_F, 5), 判定)], row.names = FALSE)
sv(WD, "t28_homogeneity")

# ----- 節点の同時ゼロ検定（スプライン側。T27 §0.2 を切り方ごとに）-----------
cat("\n--- 折れの同時ゼロ検定（スプライン側。T27 §0.2 を切り方ごとに）---\n")
wald_zero <- function(m, nms) {
  b <- coef(m); V <- vcov(m); stopifnot(all(nms %in% names(b)))
  R <- matrix(0, length(nms), length(b))
  for (j in seq_along(nms)) R[j, match(nms[j], names(b))] <- 1
  Rb <- R %*% b; c2 <- drop(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb)
  kq <- length(nms)
  data.table(自由度 = kq, chi2 = c2, p_chi2 = pchisq(c2, kq, lower.tail = FALSE),
             F値 = c2 / kq, p_F = pf(c2 / kq, kq, G - 1, lower.tail = FALSE))
}
KT <- rbindlist(lapply(SKEY, function(k) {
  sc <- SCH[[k]]; kv <- sc$spl[-1]
  allk <- c(sprintf("%s_%s", k, kv),
            unlist(lapply(c("c", "k", "f"), function(t2) sprintf("%s_%s%s", k, t2, kv))))
  rbindlist(list(
    cbind(切り方 = k, 節点 = paste(sc$knot, collapse = "/"),
          検定 = sprintf("折れ %d本 = 0（h 主効果方向）", length(kv)),
          wald_zero(MODS[[k]], sprintf("%s_%s", k, kv))),
    cbind(切り方 = k, 節点 = paste(sc$knot, collapse = "/"),
          検定 = sprintf("折れ %d本 = 0（**整備率方向**）", length(kv)),
          wald_zero(MODS[[k]], sprintf("%s_c%s", k, kv))),
    cbind(切り方 = k, 節点 = paste(sc$knot, collapse = "/"),
          検定 = sprintf("折れ %d本 = 0（coast 方向）", length(kv)),
          wald_zero(MODS[[k]], sprintf("%s_k%s", k, kv))),
    cbind(切り方 = k, 節点 = paste(sc$knot, collapse = "/"),
          検定 = sprintf("折れ %d本すべて = 0（**線形で足りるか**）", length(allk)),
          wald_zero(MODS[[k]], allk))))
}))
KT[, 判定 := ifelse(p_F < 0.05, "**棄却**", "棄却されない")]
print(KT[, .(切り方, 節点, 検定, 自由度, chi2 = round(chi2, 2),
             F値 = round(F値, 2), p_F = round(p_F, 4), 判定)], row.names = FALSE)
sv(KT, "t28_knot_tests")

# =============================================================================
# 5. theta_Q(Delta) と3項分解
# =============================================================================
# スペックは切り方ごとに5本：pool / year / quad は共通、bin / spl は切り方依存。
RSET_of <- function(k) list(pool = R_pool, year = R_year, quad = R_quad,
                            bin = SCH[[k]]$Rbin, spl = SCH[[k]]$Rspl)
JS <- c("pool", "year", "quad", "bin", "spl")
NMS <- c(pool = "(1) 線形プール", year = "(2) 年飽和・h線形【本番R3】",
         quad = "(3b) 二次", bin = "(3a) 用量ビン", spl = "(3c) 区分線形スプライン")

arows_of <- function(k, j, Dl) {
  R <- RSET_of(k)[[j]]
  A <- matrix(0, N, length(R), dimnames = list(NULL, R))
  sc <- SCH[[k]]
  if (j == "pool") {
    A[, "h"] <- Dl; A[, "D"] <- Dl * s$consol30
    A[, "G"] <- Dl * s$coast; A[, "F_"] <- Dl * s$forest
  } else if (j == "year") {
    for (jj in seq_len(K)) {
      iy <- s$gkey == keys[jj]
      A[iy, paste0("S_h_",  keys[jj])] <- Dl
      A[iy, paste0("S_D_",  keys[jj])] <- Dl * s$consol30[iy]
      A[iy, paste0("S_G_",  keys[jj])] <- Dl * s$coast[iy]
      A[iy, paste0("S_F__", keys[jj])] <- Dl * s$forest[iy]
    }
  } else if (j == "quad") {
    dh2 <- (s$h + Dl)^2 - s$h^2
    A[, "h"] <- Dl; A[, "h2"] <- dh2
    A[, "D"] <- Dl * s$consol30; A[, "D2"] <- dh2 * s$consol30
    A[, "G"] <- Dl * s$coast;    A[, "G2"] <- dh2 * s$coast
    A[, "F_"] <- Dl * s$forest;  A[, "F2"] <- dh2 * s$forest
  } else if (j == "bin") {
    b_from <- as.character(cut(s$h,      breaks = sc$brk, labels = sc$blab))
    b_to   <- as.character(cut(s$h + Dl, breaks = sc$brk, labels = sc$blab))
    for (b in sc$bnz) {
      ind <- as.integer(b_to == b) - as.integer(b_from == b)
      A[, sprintf("%s_B_%s",  k, b)] <- ind
      A[, sprintf("%s_Bc_%s", k, b)] <- ind * s$consol30
      A[, sprintf("%s_Bk_%s", k, b)] <- ind * s$coast
      A[, sprintf("%s_Bf_%s", k, b)] <- ind * s$forest
    }
  } else if (j == "spl") {
    dsp <- cbind(rep(Dl, N),
                 vapply(sc$knot, function(kk)
                   pmax(s$h + Dl - kk, 0) - pmax(s$h - kk, 0), numeric(N)))
    colnames(dsp) <- sc$spl
    for (v in sc$spl) {
      A[, sprintf("%s_%s",  k, v)] <- dsp[, v]
      A[, sprintf("%s_c%s", k, v)] <- dsp[, v] * s$consol30
      A[, sprintf("%s_k%s", k, v)] <- dsp[, v] * s$coast
      A[, sprintf("%s_f%s", k, v)] <- dsp[, v] * s$forest
    }
  }
  A
}

hbar <- s[, .(m = mean(h)), by = gkey][order(gkey)]
top5 <- hbar[order(-m)][seq_len(NTOP), sort(gkey)]
QS <- list(Q_hist = rep(TRUE, N), Q_2010 = s$gkey == "2010",
           Q_top5 = s$gkey %in% top5)

SPK <- lapply(SKEY, function(k) lapply(RSET_of(k), mkSP)); names(SPK) <- SKEY
MODK <- lapply(SKEY, function(k) list(pool = MOD0$pool, year = MOD0$year,
                                      quad = MOD0$quad, bin = MODB[[k]],
                                      spl = MODS[[k]])); names(MODK) <- SKEY

theta_one <- function(k, q, Dl) {
  i <- QS[[q]]; SP <- SPK[[k]]
  A <- lapply(JS, function(j) colMeans(arows_of(k, j, Dl)[i, , drop = FALSE]))
  names(A) <- JS
  th <- vapply(JS, function(j) sum(A[[j]] * SP[[j]]$b), 0)
  U  <- vapply(JS, function(j) drop(SP[[j]]$Sg %*% drop(SP[[j]]$Rinv %*% A[[j]])),
               numeric(G))
  sc2 <- vapply(JS, function(j) sqrt(SP[[j]]$ssc), 0)
  V <- crossprod(U) * outer(sc2, sc2); dimnames(V) <- list(JS, JS)
  list(theta = th, V = V, a = A)
}

hr("4. theta_Q(Delta=3) と3項分解：切り方で答えはどれだけ動くか")
TH <- list()
for (k in SKEY) for (q in names(QS)) for (Dl in DELTAS)
  TH[[paste(k, q, Dl)]] <- theta_one(k, q, Dl)

TT <- rbindlist(lapply(SKEY, function(k) rbindlist(lapply(names(QS), function(q)
  rbindlist(lapply(DELTAS, function(Dl) {
    r <- TH[[paste(k, q, Dl)]]; sdv <- sqrt(diag(r$V))
    rbindlist(lapply(JS, function(j) data.table(
      切り方 = k, Q = q, Delta = Dl, spec = NMS[[j]], key_ = j,
      theta = r$theta[[j]], se = sdv[[j]], t = r$theta[[j]] / sdv[[j]],
      lo = r$theta[[j]] - 1.96 * sdv[[j]], hi = r$theta[[j]] + 1.96 * sdv[[j]])))
  }))))))
for (q in names(QS)) {
  cat(sprintf("\n--- %s（Delta = %d）---\n", q, DMAIN))
  w <- dcast(TT[Q == q & Delta == DMAIN & key_ %in% c("bin", "spl")],
             key_ + spec ~ 切り方, value.var = "theta")
  # 切り方に依らない3本は BASE の行だけ出す（3切り方ぶん重複して印字されていた）
  pr <- TT[Q == q & Delta == DMAIN & key_ %in% c("pool", "year", "quad") &
             切り方 == BASE, .(spec, theta = pct(theta), t = round(t, 2))]
  cat("  切り方に依らない3本：\n")
  print(pr, row.names = FALSE)
  cat("  切り方に依存する2本（theta、％）：\n")
  print(w[, c(.(spec = spec), lapply(.SD, pct)), .SDcols = SKEY], row.names = FALSE)
}
sv(TT, "t28_theta")

# ----- 3項分解 --------------------------------------------------------------
hr("4b. 3項分解：総誤差 = 集約の誤り（RQ3）+ 関数形の誤り（RQ1）")
lin <- function(r, w) { nmj <- names(w)
  est <- sum(w * r$theta[nmj]); sdv <- sqrt(drop(t(w) %*% r$V[nmj, nmj] %*% w))
  c(est = est, se = sdv) }
GP <- rbindlist(lapply(SKEY, function(k) rbindlist(lapply(names(QS), function(q) {
  r <- TH[[paste(k, q, DMAIN)]]
  rbindlist(lapply(c("bin", "quad", "spl"), function(j) {
    W <- list(総誤差 = setNames(c(1, -1), c("pool", j)),
              集約の誤り = setNames(c(1, -1), c("pool", "year")),
              関数形の誤り = setNames(c(1, -1), c("year", j)))
    rbindlist(lapply(names(W), function(tm) { z <- lin(r, W[[tm]])
      data.table(切り方 = k, Q = q, 用量 = j, 項 = tm, 値 = z[["est"]], se = z[["se"]],
                 t = z[["est"]] / z[["se"]],
                 lo = z[["est"]] - 1.96 * z[["se"]],
                 hi = z[["est"]] + 1.96 * z[["se"]]) }))
  }))
}))))
GP[, 判定 := ifelse(abs(t) > 1.96, "**有意**", "非有意")]
for (j in c("bin", "spl")) {
  cat(sprintf("\n--- 関数形の誤り（用量 = %s）---\n", j))
  ff <- dcast(GP[項 == "関数形の誤り" & 用量 == j], Q ~ 切り方, value.var = c("値", "t"))
  # **列名で分ける。** 大きさで判定すると |t| < 1 のときに t が％書式になる。
  out <- ff[, .(Q)]
  for (kk in SKEY) set(out, j = paste0("値_", kk), value = pct(ff[[paste0("値_", kk)]]))
  for (kk in SKEY) set(out, j = paste0("t_", kk),
                       value = round(ff[[paste0("t_", kk)]], 2))
  for (kk in SKEY) set(out, j = paste0("判定_", kk),
                       value = ifelse(abs(ff[[paste0("t_", kk)]]) > 1.96, "有意", "—"))
  print(out, row.names = FALSE)
}
cat("\n--- 集約の誤り（**定義上 theta^pool - theta^year なので切り方に依らない**）---\n")
print(dcast(GP[項 == "集約の誤り" & 用量 == "bin"], Q ~ 切り方, value.var = "値")[
  , c(.(Q = Q), lapply(.SD, pct)), .SDcols = SKEY], row.names = FALSE)
sv(GP, "t28_funcform_gap")

# =============================================================================
# 6. 検算
# =============================================================================
hr("5. 検算（落ちうるもの／恒等式から自動なものを区別する）")

# --- 検算A：手組みの設計行列が fixest を再現するか（切り方ごと）------------
chkA <- rbindlist(lapply(SKEY, function(k) {
  SP <- SPK[[k]]; sc <- SCH[[k]]
  tgt <- list(c("spl", sprintf("%s_sp1", k)), c("spl", sprintf("%s_csp1", k)),
              c("spl", sprintf("%s_c%s", k, tail(sc$spl, 1))),
              c("bin", sprintf("%s_Bc_%s", k, tail(sc$bnz, 1))),
              c("bin", sprintf("%s_B_%s",  k, sc$bnz[1])))
  rbindlist(lapply(tgt, function(z) {
    j <- z[1]; v <- z[2]; R <- RSET_of(k)[[j]]
    a <- as.numeric(R == v); stopifnot(sum(a) == 1)
    qfj <- function(aa) { zz <- drop(SP[[j]]$Rinv %*% aa)
                          SP[[j]]$ssc * sum((SP[[j]]$Sg %*% zz)^2) }
    data.table(切り方 = k, スペック = j, 係数 = v,
               手組み = sum(a * SP[[j]]$b), fixest = unname(coef(MODK[[k]][[j]])[v]),
               手組みse = sqrt(qfj(a)), fixestse = unname(se(MODK[[k]][[j]])[v]))
  }))
}))
chkA[, `:=`(誤差_b = abs(手組み - fixest) / abs(fixest),
            誤差_se = abs(手組みse - fixestse) / fixestse)]
cat(sprintf("検算A 手組み vs fixest（%d本）：係数の相対誤差 最大 %.1e、se 最大 %.1e\n",
            nrow(chkA), max(chkA$誤差_b), max(chkA$誤差_se)))
stopifnot(all(chkA$誤差_b < 1e-8), all(chkA$誤差_se < 1e-8))

# --- 検算B：切り方に依らないはずの量が本当に動かないか（**落ちうる**）-----
# pool / year / quad は BRK を含まないので theta も se も一致しなければならない。
# **これは落ちうる検算である**：列の前置きを間違えて bin の列が pool 式に
# 混ざれば即座に壊れる。
inv <- TT[key_ %in% c("pool", "year", "quad")]
invw <- dcast(inv, Q + Delta + key_ ~ 切り方, value.var = "theta")
errB <- max(abs(invw[[BASE]] - invw[[setdiff(SKEY, BASE)[1]]]),
            abs(invw[[BASE]] - invw[[setdiff(SKEY, BASE)[2]]]))
invs <- dcast(inv, Q + Delta + key_ ~ 切り方, value.var = "se")
errBs <- max(abs(invs[[BASE]] - invs[[setdiff(SKEY, BASE)[1]]]),
             abs(invs[[BASE]] - invs[[setdiff(SKEY, BASE)[2]]]))
agg <- dcast(GP[項 == "集約の誤り" & 用量 == "bin"], Q ~ 切り方, value.var = "値")
errAgg <- max(abs(agg[[BASE]] - agg[[setdiff(SKEY, BASE)[1]]]),
              abs(agg[[BASE]] - agg[[setdiff(SKEY, BASE)[2]]]))
cat(sprintf("検算B 切り方に依らない量の不変性（**落ちうる**）：theta %.1e、se %.1e、集約の誤り %.1e\n",
            errB, errBs, errAgg))
stopifnot(errB < 1e-12, errBs < 1e-12, errAgg < 1e-12)

# --- 検算C：用量軸の恒等式（**落ちうる**）／sum_b w_b = 1（**自動**）-------
cat(sprintf("検算C 用量軸の恒等式（**落ちうる**）：誤差 最大 %.1e\n",
            max(ID[項目 == "恒等式の誤差", 値])))
cat(sprintf("       sum_b w_b = 1 は **D = sum_b 1[b]D の分割から自動**（最大乖離 %.1e）。\n",
            max(abs(WT[, .(z = sum(w)), by = 切り方]$z - 1))))
cat("       -> **これは恒等式の確認であって検算ではない**（T27 所見4 の教訓）。\n")

# --- 検算D：独立経路。fixest の coef/vcov から theta と se を組み直す -------
# 手組み（qr + 積み上げ sandwich）と Rinv も Sg も ssc も共有しない。
# **T27 所見1 の教訓**：同じ材料から同じ式で作った2つの量を比べても落ちない。
chkD <- rbindlist(lapply(SKEY, function(k) rbindlist(lapply(names(QS), function(q)
  rbindlist(lapply(DELTAS, function(Dl) {
    i <- QS[[q]]; r <- TH[[paste(k, q, Dl)]]
    rbindlist(lapply(JS, function(j) {
      a <- colMeans(arows_of(k, j, Dl)[i, , drop = FALSE]); nm <- names(a)
      cf <- coef(MODK[[k]][[j]]); V <- vcov(MODK[[k]][[j]])
      stopifnot(all(nm %in% names(cf)), all(nm %in% rownames(V)))
      th_f <- sum(a * cf[nm]); se_f <- sqrt(drop(t(a) %*% V[nm, nm] %*% a))
      data.table(切り方 = k, Q = q, Delta = Dl, spec = j,
                 theta_fixest = th_f, theta_hand = r$theta[[j]],
                 se_fixest = se_f, se_hand = sqrt(diag(r$V))[[j]],
                 err_th = abs(th_f - r$theta[[j]]) / pmax(abs(th_f), 1e-12),
                 err_se = abs(se_f - sqrt(diag(r$V))[[j]]) / se_f)
    }))
  }))))))
cat(sprintf("検算D **独立経路**（fixest の coef/vcov から組み直す。%d通り）：\n", nrow(chkD)))
cat(sprintf("       全体：theta %.1e、se %.1e\n", max(chkD$err_th), max(chkD$err_se)))
cat(sprintf("       bin のみ：theta %.1e、se %.1e／spl のみ：theta %.1e、se %.1e\n",
            max(chkD[spec == "bin", err_th]), max(chkD[spec == "bin", err_se]),
            max(chkD[spec == "spl", err_th]), max(chkD[spec == "spl", err_se])))
stopifnot(max(chkD$err_th) < 1e-9, max(chkD$err_se) < 1e-8)
sv(chkD, "t28_check_independent")

# --- 検算E：切り方 A が T22・T23・T27 を再現するか（**落ちうる**）----------
# A は現行の切り方なので、既存の出力と一致しなければならない。
rep_ok <- data.table(項目 = character(0), 本スクリプト = numeric(0),
                     既存 = numeric(0), 相対誤差 = numeric(0))
old_theta <- file.path(OUT, "t27_theta.csv")
if (file.exists(old_theta)) {
  o <- fread(old_theta, encoding = "UTF-8")
  n2 <- TT[切り方 == BASE, .(Q, Delta, key_, theta_new = theta)]
  cmp <- merge(o[, .(Q, Delta, key_, theta_old = theta)], n2,
               by = c("Q", "Delta", "key_"))
  stopifnot(nrow(cmp) > 0)
  rep_ok <- rbind(rep_ok, data.table(
    項目 = "theta（T27 の全セル）", 本スクリプト = max(abs(cmp$theta_new)),
    既存 = max(abs(cmp$theta_old)),
    相対誤差 = max(abs(cmp$theta_new - cmp$theta_old) / pmax(abs(cmp$theta_old), 1e-12))))
  cat(sprintf("検算E 切り方 %s が T27 の theta を再現（**落ちうる**。%d セル）：相対誤差 最大 %.1e\n",
              BASE, nrow(cmp), rep_ok[.N, 相対誤差]))
  stopifnot(rep_ok[.N, 相対誤差] < 1e-8)
} else {
  cat("検算E t27_theta.csv が無いのでスキップ（t27_spline.R を先に走らせること）\n")
}
# T22 の看板の数値（11日+ の w とプール値比）
a_top <- WT[切り方 == BASE][.N]
cat(sprintf("       T22 の看板の再現：%s の w = %+.4f（T22 は +0.9700）、プール値比 %+.1f%%（T22 は +79.8%%）\n",
            a_top$区間, a_top$w, 100 * a_top$プール値比))

# =============================================================================
# 7. 看板は生き残るか（**すべて数値から導出する。文をハードコードしない**）
# =============================================================================
hr("6. 看板は切り方に生き残るか")

# (1) 重みの集中：最上位ビンの w とその標本比
conc <- WT[, .(最上位区間 = 区間[.N], w_top = w[.N], 標本比_top = 標本比[.N],
               寄与比_top = プール値比[.N],
               w_負のビン = sum(w < 0), ビン数 = .N,
               w_上位1本の比 = max(w) / sum(abs(w))), by = 切り方]
cat("--- (1) 重みの集中（T22 の看板）---\n")
print(conc[, .(切り方, 最上位区間, n_比 = sprintf("%.1f%%", 100 * 標本比_top),
               w_top = round(w_top, 4),
               寄与比 = sprintf("%+.1f%%", 100 * 寄与比_top),
               `w<0 のビン` = sprintf("%d / %d", w_負のビン, ビン数))],
      row.names = FALSE)
cat(sprintf("→ 最上位ビンの重みは %.4f〜%.4f（標本比 %.1f%%〜%.1f%%）。**%s**\n",
            min(conc$w_top), max(conc$w_top),
            100 * min(conc$標本比_top), 100 * max(conc$標本比_top),
            if (all(conc$w_top > 0.5))
              sprintf("どの切り方でも最上位ビンに重みの過半が乗る（最小 %.1f%%）。集中は切り方の産物ではない。",
                      100 * min(conc$w_top))
            else sprintf("切り方によって過半に届かないものがある（最小 %.4f）。集中は切り方に依存する。",
                         min(conc$w_top))))
cat(sprintf("  **負の重みは %s**（%s）。\n",
            if (all(conc$w_負のビン > 0)) "どの切り方でも出る"
            else if (all(conc$w_負のビン == 0)) "どの切り方でも出ない"
            else "切り方に依存する",
            paste(sprintf("%s %d/%d本", conc$切り方, conc$w_負のビン, conc$ビン数),
                  collapse = "、")))

# (2) 同質性（交差項が h について線形か）
cat("\n--- (2) 交差項が h について線形という仮定 ---\n")
rej <- WD[!is.na(p_F)]
cat(sprintf("→ %d通りのうち棄却は %d通り（%s）。**%s**\n",
            nrow(rej), rej[p_F < 0.05, .N],
            paste(sprintf("%s p_F %.4f", rej$切り方, rej$p_F), collapse = "、"),
            if (rej[p_F < 0.05, .N] == nrow(rej))
              "どの切り方でも棄却される。線形の棄却は切り方の産物ではない。"
            else sprintf("棄却されない切り方がある（%s）。線形の棄却は切り方に依存する。",
                         paste(rej[p_F >= 0.05, 切り方], collapse = "、"))))
kl <- KT[grepl("線形で足りるか", 検定)]
cat(sprintf("  スプライン側（折れの同時ゼロ）：%d通りのうち棄却は %d通り（%s）。\n",
            nrow(kl), kl[p_F < 0.05, .N],
            paste(sprintf("節点 %s p_F %.4f", kl$節点, kl$p_F), collapse = "、")))

# (3) theta_Q の幅
cat("\n--- (3) theta_Q(3) は切り方でどれだけ動くか ---\n")
rng <- TT[Delta == DMAIN & key_ %in% c("bin", "spl"),
          .(最小 = min(theta), 最大 = max(theta), 幅 = max(theta) - min(theta)),
          by = .(Q, key_)]
print(rng[, .(Q, 用量 = key_, 最小 = pct(最小), 最大 = pct(最大), 幅 = pct(幅))],
      row.names = FALSE)
tp <- TT[Delta == DMAIN & key_ == "pool" & 切り方 == BASE, abs(theta)]
cat(sprintf("→ 切り方による幅は %s〜%s %%pt。theta^pool 自身の大きさは %s。\n",
            pct(min(rng$幅)), pct(max(rng$幅)), pct(mean(tp))))
cat(sprintf("  **%s**\n", if (max(rng$幅) > mean(tp))
  "切り方による幅が theta^pool 自身の大きさを超える。切り方は答えを変えるダイヤルである。"
  else "切り方による幅は theta^pool 自身の大きさより小さい。"))

# (4) 関数形の誤りの有意性（T27 §0.1 は切り方に生き残るか）
cat("\n--- (4) 関数形の誤り（T27 §0.1 は切り方に生き残るか）---\n")
ffa <- GP[項 == "関数形の誤り"]
JLAB <- c(bin = "用量ビン", quad = "二次", spl = "区分線形スプライン")
tab4 <- ffa[, .(通り数 = .N, 有意 = sum(abs(t) > 1.96)), by = .(切り方, 用量)]
print(dcast(tab4, 切り方 ~ 用量, value.var = "有意"), row.names = FALSE)
sig_j <- ffa[abs(t) > 1.96, sort(unique(用量))]
ns_j  <- setdiff(c("bin", "quad", "spl"), sig_j)
cat(sprintf("→ %d通り（3形 x %dQ x %d切り方）のうち有意は %d通り。\n",
            nrow(ffa), length(QS), length(SKEY), ffa[abs(t) > 1.96, .N]))
if (length(sig_j) == 0) {
  cat("  **どの形・どの Q・どの切り方でも有意にならない。**\n")
} else {
  cat(sprintf("  有意になる形は**%s**である。%s\n",
              paste(JLAB[sig_j], collapse = "・"),
              if (length(ns_j) == 0) "" else
                sprintf("**%sではどの Q でもどの切り方でも非有意になる。**",
                        paste(JLAB[ns_j], collapse = "と"))))
  bysch <- ffa[abs(t) > 1.96, .(形 = paste(sort(unique(用量)), collapse = "・"),
                                n = .N), by = 切り方]
  cat(sprintf("  切り方別：%s\n",
              paste(sprintf("%s %d通り（%s）", bysch$切り方, bysch$n, bysch$形),
                    collapse = "、")))
  cat(sprintf("  **%s**\n", if (all(sig_j == "bin"))
    "T27 §0.1 の「有意なのはビンだけ」は、切り方を変えても生き残る。"
    else "T27 §0.1 の「有意なのはビンだけ」は、切り方を変えると生き残らない。"))
}
sv(conc, "t28_concentration")
sv(rng,  "t28_theta_range")

cat("\n完了。\n")
