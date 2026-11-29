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
# §0.1 が分けた2つのダイヤル。**混ぜて「切り方の幅」と呼ばない**（レビュー所見）。
DIAL_GRAIN <- "B"   # 粒度：正のビンを2本に潰す（自由度が落ちる）
DIAL_EDGE  <- "D"   # 境界位置：ビン本数・自由度は BASE と同じで切れ目だけ動かす
stopifnot(BASE %in% SKEY, DIAL_GRAIN %in% SKEY, DIAL_EDGE %in% SKEY)

# BRK -> 節点（内側の切れ目 + 1）。outline §7.3 の指定で選択の余地はない。
# **内側の切れ目が無い切り方では黙って Inf を返さず、ここで落とす。**
knot_of <- function(brk) {
  int <- brk[-c(1, 2, length(brk))]
  stopifnot(length(int) >= 1, all(is.finite(int)))
  int + 1
}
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
    # SD は D の分割、Sh/SG/SF は h の分割。**両者のゼロ判定が食い違うビンが
    # あると h・G・F_ が span(Rdose) から外れ、恒等式が診断なしで壊れる。**
    # 現データでは b0 のみが両方ゼロで一致するが、将来ずれたらここで落とす。
    nzD <- sum(abs(s$D * ind)) > 0
    nzh <- sum(abs(s$h * ind)) > 0
    if (nzh != nzD)
      stop(sprintf(paste0("%s ビン %s：h と D のゼロ判定が食い違う（h %s / D %s）。",
                          "このビンは consol30 が全観測でゼロなので、SD 列だけを",
                          "落とす実装に分ける必要がある。"), k, b, nzh, nzD))
    if (!nzD) next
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
cat("  **F値 = chi2 / 自由度 なので、自由度の違う切り方の間で F値 の大小を\n")
cat("  「検出力」として読んではならない。** 証拠の強さは chi2 と p_F で比べる。\n")
cat(sprintf("  %s\n", paste(sprintf("%s：自由度 %d、chi2 %.2f、p_F %.5f",
                                     WD$切り方, WD$自由度, WD$chi2, WD$p_F),
                             collapse = " ／ ")))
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
          検定 = sprintf("折れ %d本 = 0（forest 方向）", length(kv)),
          wald_zero(MODS[[k]], sprintf("%s_f%s", k, kv))),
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
# **用量軸飽和も必ず含める。** 看板の delta_b・se_b・w は PART 2 の手組み
# （mkSP + qf）経路だけから出ており、恒等式と chi2 は sc$bdose の順序が
# 入れ替わっても通ってしまう。fixest と突き合わせればラベルのずれで落ちる。
chkA <- rbind(chkA, rbindlist(lapply(SKEY, function(k) {
  sc <- SCH[[k]]; sp <- SPD[[k]]
  qfd <- function(aa) { zz <- drop(sp$Rinv %*% aa); sp$ssc * sum((sp$Sg %*% zz)^2) }
  rbindlist(lapply(sc$bdose, function(b) {
    v <- sprintf("%s_SD_%s", k, b)
    a <- as.numeric(sc$Rdose == v); stopifnot(sum(a) == 1)
    data.table(切り方 = k, スペック = "dose", 係数 = v,
               手組み = sum(a * sp$b), fixest = unname(coef(MODD[[k]])[v]),
               手組みse = sqrt(qfd(a)), fixestse = unname(se(MODD[[k]])[v]))
  }))
})))
chkA[, `:=`(誤差_b = abs(手組み - fixest) / abs(fixest),
            誤差_se = abs(手組みse - fixestse) / fixestse)]
cat(sprintf("検算A 手組み vs fixest（%d本）：係数の相対誤差 最大 %.1e、se 最大 %.1e\n",
            nrow(chkA), max(chkA$誤差_b), max(chkA$誤差_se)))
cat(sprintf("       うち**用量軸飽和 %d本**（看板の delta_b の出所）：係数 %.1e、se %.1e\n",
            chkA[スペック == "dose", .N], max(chkA[スペック == "dose", 誤差_b]),
            max(chkA[スペック == "dose", 誤差_se])))
stopifnot(all(chkA$誤差_b < 1e-8), all(chkA$誤差_se < 1e-8),
          chkA[スペック == "dose", .N] == sum(vapply(SKEY, function(k)
            length(SCH[[k]]$bdose), 0L)))

# --- 検算B：切り方に依らない量の不変性（**自動。検算ではない**）------------
# **これは落ちうる検算ではない**（初稿はそう書いていた。レビューで撤回）。
# RSET_of(k) の pool/year/quad は R_pool/R_year/R_quad をそのまま返し、k にも
# BRK にも依存しない。arows_of(k, j, Dl) も pool/year/quad の枝では k を使わ
# ない。つまり3本は切り方をまたいで**同一のオブジェクト**であり、誤差は構造
# から literal に 0.0e+00 になる。**列の前置きを誤っても壊れない**（3本は切り
# 方固有の列名を一度も参照しないので、混ざりようがない）。
# **落ちうる版は検算E** である（同じ3本の theta を T27 の独立な出力と突き合わ
# せる）。以下は構造の表明に留める。T27 所見4（sum_b w_b = 1）と同じ扱い。
inv  <- TT[key_ %in% c("pool", "year", "quad")]
mxdev <- function(d) { sk <- intersect(SKEY, names(d))
  max(vapply(sk, function(kk) max(abs(d[[kk]] - d[[BASE]])), 0)) }
errB   <- mxdev(dcast(inv, Q + Delta + key_ ~ 切り方, value.var = "theta"))
errBs  <- mxdev(dcast(inv, Q + Delta + key_ ~ 切り方, value.var = "se"))
errAgg <- mxdev(dcast(GP[項 == "集約の誤り" & 用量 == "bin"], Q ~ 切り方,
                      value.var = "値"))
cat(sprintf("検算B 切り方に依らない量の不変性（**自動。構造から 0 になるので検算ではない**）：\n"))
cat(sprintf("       theta %.1e、se %.1e、集約の誤り %.1e（%d切り方すべてを比較）\n",
            errB, errBs, errAgg, length(SKEY)))
cat("       -> **literal に 0.0e+00 であること自体が「自動」の徴**である（T27 所見4）。\n")
cat("       -> 落ちうる版は**検算E**（同じ3本を T27 の独立な出力と突き合わせる）。\n")
stopifnot(errB == 0, errBs == 0, errAgg == 0)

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
  # **カバー率も検算の一部**：key_ や Q の綴りが変われば突き合わせが黙って
  # 縮むのに、doc は「全45セル」と言い続けてしまう。件数を要求する。
  nexp <- min(nrow(o[key_ %in% JS]), nrow(n2))
  if (nrow(cmp) != nexp)
    stop(sprintf("検算E T27 との突き合わせが %d セル（期待 %d）。key_ か Q の綴りが変わっている。",
                 nrow(cmp), nexp))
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
# T22 の看板の数値を**比較する**。初稿は cat するだけで比較していなかった
# （レビュー所見）。基準値の出典は `261109_dose_dependence_T22.md` §0・§2・§4。
a_top <- WT[切り方 == BASE][.N]
t22 <- data.table(
  項目     = c("最上位ビンの w", "最上位ビンのプール値比(%)", "同質性 chi2"),
  本script = c(a_top$w, 100 * a_top$プール値比, WD[切り方 == BASE, chi2]),
  T22      = c(0.9700, 79.8, 17.70),
  許容     = c(5e-5,   0.05,  0.05))
t22[, 乖離 := abs(本script - T22)]
print(t22[, .(項目, 本script = round(本script, 4), T22, 乖離 = signif(乖離, 2))],
      row.names = FALSE)
if (any(t22$乖離 > t22$許容))
  stop(sprintf("検算E T22 の再現が崩れた：%s",
               paste(t22[乖離 > 許容,
                         sprintf("%s %.4f vs %.4f", 項目, 本script, T22)],
                     collapse = "、")))
cat(sprintf("       T22 の看板3件を再現（**落ちうる**）：最大乖離 %.1e\n", max(t22$乖離)))

# =============================================================================
# 7. 看板は生き残るか（**すべて数値から導出する。文をハードコードしない**）
# =============================================================================
hr("6. 看板は切り方に生き残るか")

# (1) 重みの集中：最上位ビンの w とその標本比
conc <- WT[, .(最上位区間 = 区間[.N], w_top = w[.N], 標本比_top = 標本比[.N],
               寄与比_top = プール値比[.N],
               w_負のビン = sum(w < 0), ビン数 = .N,
               w_上位1本の比 = max(w) / sum(abs(w))), by = 切り方]
# **観測あたりの集中度**＝最上位ビンの w をその標本比で割ったもの。
# 手計算すると間違える（初稿は 12.8 / 5.9 / 20.3 と書いていたが
# 正しくは 12.70 / 5.94 / 20.47）のでここで出して CSV に載せる。
conc[, w_標本比倍 := w_top / 標本比_top]
cat("--- (1) 重みの集中（T22 の看板）---\n")
print(conc[, .(切り方, 最上位区間, n_比 = sprintf("%.1f%%", 100 * 標本比_top),
               w_top = round(w_top, 4),
               寄与比 = sprintf("%+.1f%%", 100 * 寄与比_top),
               観測あたり = sprintf("%.2f倍", w_標本比倍),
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
          .(最小 = min(theta), 最大 = max(theta), 全幅 = max(theta) - min(theta)),
          by = .(Q, key_)]
# **§0.1 が分けた2つのダイヤルを混ぜて「切り方の幅」と呼ばない**（レビュー所見）。
# 全幅 = max - min は粒度（B）を含むので、境界位置だけを動かした幅と別物。
dl <- dcast(TT[Delta == DMAIN & key_ %in% c("bin", "spl")],
            Q + key_ ~ 切り方, value.var = "theta")
dl[, `:=`(境界位置 = abs(get(BASE) - get(DIAL_EDGE)),
          粒度     = abs(get(BASE) - get(DIAL_GRAIN)))]
rng <- merge(rng, dl[, .(Q, key_, 境界位置, 粒度)], by = c("Q", "key_"))
print(rng[, .(Q, 用量 = key_, 最小 = pct(最小), 最大 = pct(最大), 全幅 = pct(全幅),
              `境界位置のみ` = pct(境界位置), `粒度のみ` = pct(粒度))],
      row.names = FALSE)
tp <- TT[Delta == DMAIN & key_ == "pool" & 切り方 == BASE, abs(theta)]
cat(sprintf("→ 全幅 %s〜%s（theta^pool 自身は %s）。\n",
            pct(min(rng$全幅)), pct(max(rng$全幅)), pct(mean(tp))))
cat(sprintf("  **ダイヤルを分けると**：境界位置のみ（%s vs %s。本数・自由度は同じ）%s〜%s、粒度のみ（%s vs %s）%s〜%s。\n",
            BASE, DIAL_EDGE, pct(min(rng$境界位置)), pct(max(rng$境界位置)),
            BASE, DIAL_GRAIN, pct(min(rng$粒度)), pct(max(rng$粒度))))
for (jj in c("bin", "spl")) {
  rj <- rng[key_ == jj]
  cat(sprintf("  %s：境界位置 最大 %s／粒度 最大 %s -> **%s**\n",
              jj, pct(max(rj$境界位置)), pct(max(rj$粒度)),
              if (max(rj$境界位置) > max(rj$粒度)) "幅を作るのは境界位置"
              else "幅を作るのは粒度（ビン・節点の本数）"))
}
cat(sprintf("  theta^pool との比較：**%s**\n", if (max(rng$全幅) > mean(tp))
  "全幅が theta^pool 自身の大きさを超える。切り方は答えを変えるダイヤルである。"
  else "全幅でも theta^pool 自身の大きさより小さい。"))

# (4) 関数形の誤りの有意性（T27 §0.1 は切り方に生き残るか）
cat("\n--- (4) 関数形の誤り（T27 §0.1 は切り方に生き残るか）---\n")
ffa <- GP[項 == "関数形の誤り"]
JLAB <- c(bin = "用量ビン", quad = "二次", spl = "区分線形スプライン")
# **二次は切り方に依存しない**（R_quad は BRK を参照しない）。3形 x 3Q x 3切り方
# = 27 と書くと quad を3重に数えるので、**独立な検定の数**で数える（レビュー所見）。
nd <- ffa[, .(切り方不変 = uniqueN(round(値, 12)) <= length(QS)), by = 用量]
nd[, 独立な検定 := ifelse(切り方不変, length(QS), length(QS) * length(SKEY))]
nd <- merge(nd, ffa[, .(有意_生 = sum(abs(t) > 1.96)), by = 用量], by = "用量")
nd[, 有意 := ifelse(切り方不変, as.integer(有意_生 / length(SKEY)), 有意_生)]
print(nd[, .(用量, 切り方不変, 独立な検定, 有意)], row.names = FALSE)
cat(sprintf("→ **独立な検定 %d本のうち有意は %d本**（3形 x %dQ x %d切り方 = %d と書くと\n",
            sum(nd$独立な検定), sum(nd$有意), length(QS), length(SKEY), nrow(ffa)))
cat(sprintf("   二次を%d重に数えることになる）。用量ビンだけで見れば %d / %d。\n",
            length(SKEY), nd[用量 == "bin", 有意], nd[用量 == "bin", 独立な検定]))
tab4 <- ffa[, .(通り数 = .N, 有意 = sum(abs(t) > 1.96)), by = .(切り方, 用量)]
print(dcast(tab4, 切り方 ~ 用量, value.var = "有意", fill = 0L), row.names = FALSE)

# **閾値越えだけで「生き残らない」と書かない**（レビュー所見。T6・T23 で §10 に
# 入れた規律）。(i) 区間を出す (ii) 有意性の消え方を点推定と se に分ける
# (iii) **切り方をまたぐ差そのものは検定していない**ことを明示する。
for (jj in c("bin", "quad", "spl")) {
  cat(sprintf("\n  [%s]\n", JLAB[jj]))
  print(ffa[用量 == jj][order(Q, 切り方),
            .(Q, 切り方, 値 = pct(値), se = pct(se), t = round(t, 2),
              CI = sprintf("[%s, %s]", pct(lo), pct(hi)),
              判定 = ifelse(abs(t) > 1.96, "有意", "—"))], row.names = FALSE)
}
ed <- merge(ffa[切り方 == BASE,      .(用量, Q, 値0 = 値, se0 = se, t0 = t, lo0 = lo, hi0 = hi)],
            ffa[切り方 == DIAL_EDGE, .(用量, Q, 値1 = 値, se1 = se, t1 = t, lo1 = lo, hi1 = hi)],
            by = c("用量", "Q"))
ed[, `:=`(点推定の比 = 値1 / 値0, seの比 = se1 / se0, t_点のみ = 値1 / se0,
          重なり = pmin(hi0, hi1) - pmax(lo0, lo1))]
cat(sprintf("\n  **%s -> %s（境界位置だけを動かす。ビン本数・自由度は同じ）の内訳**\n",
            BASE, DIAL_EDGE))
print(ed[用量 == "bin", .(Q, 点推定 = sprintf("%s -> %s", pct(値0), pct(値1)),
                          se = sprintf("%s -> %s", pct(se0), pct(se1)),
                          t = sprintf("%+.2f -> %+.2f", t0, t1),
                          `t(se を固定し点推定だけ動かす)` = sprintf("%+.2f", t_点のみ),
                          CI = ifelse(重なり > 0, "**重なる**", "重ならない"))],
      row.names = FALSE)
eb <- ed[用量 == "bin"]
cat(sprintf("  → 主因は**%s**（se の比 %.2f〜%.2f、点推定の比 %.2f〜%.2f）。\n",
            if (max(abs(log(eb$seの比))) < max(abs(log(abs(eb$点推定の比)))))
              "点推定の縮み" else "se の膨張",
            min(eb$seの比), max(eb$seの比),
            min(eb$点推定の比), max(eb$点推定の比)))
cat(sprintf("  → se を %s のまま点推定だけ %s に替えても |t| は %.2f 以下で非有意。\n",
            BASE, DIAL_EDGE, max(abs(eb$t_点のみ))))
cat("  **ただし A と D の差そのものは検定していない。** theta_one は切り方の内側で\n")
cat("  しか同時分散共分散を作らないので bin_A と bin_D の共分散はどこにも無く、\n")
cat("  差の se を出せない。上の CI 欄は検定ではなく記述である。\n")

sig_j <- ffa[abs(t) > 1.96, sort(unique(用量))]
ns_j  <- setdiff(c("bin", "quad", "spl"), sig_j)
if (length(sig_j) == 0) {
  cat("\n  **どの形・どの Q・どの切り方でも有意にならない。**\n")
} else {
  cat(sprintf("\n  有意になる形は**%s**である。%s\n",
              paste(JLAB[sig_j], collapse = "・"),
              if (length(ns_j) == 0) "" else
                sprintf("**%sではどの Q でもどの切り方でも非有意になる。**",
                        paste(JLAB[ns_j], collapse = "と"))))
  bysch <- ffa[, .(有意 = sum(abs(t) > 1.96),
                   形 = paste(sort(unique(用量[abs(t) > 1.96])), collapse = "・")),
               by = 切り方]
  cat(sprintf("  切り方別：%s\n",
              paste(sprintf("%s %d通り%s", bysch$切り方, bysch$有意,
                            ifelse(bysch$形 == "", "", sprintf("（%s）", bysch$形))),
                    collapse = "、")))
  cat(sprintf("  **%s**\n", if (all(sig_j == "bin"))
    "T27 §0.1 の「有意なのはビンだけ」は、切り方を変えても生き残る。"
    else "T27 §0.1 の「有意なのはビンだけ」は、切り方を変えると生き残らない。"))
  cat(sprintf("  **「ビンなら有意」の方は%s**：ビンの %d / %d しか有意でない。\n",
              if (nd[用量 == "bin", 有意] == nd[用量 == "bin", 独立な検定])
                "生き残る" else "生き残らない",
              nd[用量 == "bin", 有意], nd[用量 == "bin", 独立な検定]))
}
sv(conc, "t28_concentration")
sv(rng,  "t28_theta_range")

cat("\n完了。\n")
