# =============================================================================
# T27: 区分線形スプライン —— RQ1 の関数形のはしごの4本目
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t27_spline.R
#
# 入力 : research/model/kanto_panel_2000_2023.csv
#        results/city_coastdist.csv / city_forest.csv
# 出力 : research/model/output/t27_*.csv と標準出力
#
# -----------------------------------------------------------------------------
# 何を埋める穴か
# -----------------------------------------------------------------------------
# `261102_outline.md` §7.3 は RQ1 の関数形について「許容されるのは3形だけ」とし、
# そのうち**区分線形スプラインだけが未実施**だった（用量ビンと二次は T22・T23 で済）。
# 条件は2つ指定されている：
#   (a) **節点を事前指定・ペナルティなし**
#   (b) **節点はビンの切れ目 3/6/11日に合わせる**
# ペナルティ付き平滑化（GAM・P-spline）は §6.2.4・§10 で**設計上禁止**である
# （sum_t w_t = 1 が壊れて「重み」が重みでなくなる）。
#
# -----------------------------------------------------------------------------
# 区分線形が許される理由（§7.3 が一行で書くと言っている内容の実体）
# -----------------------------------------------------------------------------
# 節点 k を固定すると、基底は
#     s1(h) = h,  s2(h) = (h-3)+,  s3(h) = (h-6)+,  s4(h) = (h-11)+
# であり、**h の関数としては非線形だが係数については線形**である。したがって
#   - FWL も qr も効く（恒等式が finite sample で閉じる）
#   - sum_t w_{D,t} = 1 も保つ
#   - theta が係数の**固定重み線形結合**なので、点推定・se・CI が同じ VCV から出る
# ペナルティを入れると b がデータ依存の縮小を受けるので、この3つすべてが壊れる。
# **だから「節点固定・ペナルティなし」が条件なのであって、好みの問題ではない。**
#
# -----------------------------------------------------------------------------
# 出すもの
# -----------------------------------------------------------------------------
#   PART 1  基底と節点の妥当性（サポート・各区間の観測数）
#   PART 2  5スペックの当てはめと、恒等式・sum w の検算
#   PART 3  theta_Q(Delta=3) をスプラインで評価し、T23 の表に4本目として入れる
#   PART 4  dm/dh の区間別勾配と符号反転点（二次の h*=5.62日・T22 のビンと比較）
#   PART 5  節点は要るのか（スプライン項の同時ゼロ検定＝線形で足りるかの検定）
#   PART 6  スプラインは二次とビンのどちらに近いか（入れ子でないので距離で見る）
#
# **事前に決めたこと（左辺を見ていない）**：節点 3/6/11、Delta=3、Q の3種類。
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

CTRL  <- c("GSR_78", "APCP_78")
HEAT  <- "obs_HD35"
DELTAS <- c(1, 3, 6)              # T23 と同一。本番は 3
DMAIN  <- 3
NTOP   <- 5
BRK  <- c(-1, 0, 2, 5, 10, Inf)   # T22・T23 と同一
BLAB <- c("b0", "b1_2", "b3_5", "b6_10", "b11p")
# **節点。outline §7.3 の指定どおりビンの切れ目に合わせる。統計量で動かさない。**
KNOT <- c(3, 6, 11)

sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }
pct <- function(x, k = 3) sprintf(paste0("%+.", k, "f%%"), 100 * x)
hr  <- function(t) cat("\n", strrep("=", 78), "\n", t, "\n", strrep("=", 78), "\n", sep = "")

# =============================================================================
# 1. 標本（T20–T26 と同一の作り方）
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
s[, h := get(HEAT)]
s[, `:=`(D = h * consol30, G = h * coast, F_ = h * forest,
         h2 = h^2, D2 = h^2 * consol30, G2 = h^2 * coast, F2 = h^2 * forest)]
s[, gkey := as.character(year)]
keys <- sort(unique(s$gkey)); K <- length(keys)
N <- nrow(s); G <- uniqueN(s$city_id); K_FE <- G + K - 1

lv <- character(0)
for (v in c("consol30", "coast", "forest")) for (k in keys[-1]) {
  n <- sprintf("L%s_%s", v, k); set(s, j = n, value = s[[v]] * as.integer(s$gkey == k))
  lv <- c(lv, n)
}
satnm <- function(v) paste0("S_", v, "_", keys)
for (v in c("h", "D", "G", "F_")) for (j in seq_len(K))
  set(s, j = paste0("S_", v, "_", keys[j]), value = s[[v]] * as.integer(s$gkey == keys[j]))
s[, hb := cut(h, breaks = BRK, labels = BLAB)]
BNZ <- BLAB[-1]
binnm <- function(tag) paste0("B", tag, "_", BNZ)
MULT <- list(rep(1, N), s$consol30, s$coast, s$forest)
TAGS <- c("", "c", "k", "f")
for (ti in seq_along(TAGS)) for (b in BNZ)
  set(s, j = paste0("B", TAGS[ti], "_", b),
      value = MULT[[ti]] * as.integer(as.character(s$hb) == b))

# ----- スプライン基底 --------------------------------------------------------
# 連続な区分線形：s1 = h、s_{m+1} = (h - KNOT[m])+。h=0 で全部 0 なので、
# 市町村FE・年FE と重複する定数項は生まれない。
SPL <- c("sp1", sprintf("sp%d", seq_along(KNOT) + 1))
set(s, j = "sp1", value = s$h)
for (m in seq_along(KNOT))
  set(s, j = sprintf("sp%d", m + 1), value = pmax(s$h - KNOT[m], 0))
# 修飾変数との交差（整備率・海岸距離・森林）
splnm <- function(tag) paste0(tag, SPL)
for (ti in seq_along(TAGS)) if (TAGS[ti] != "") for (v in SPL)
  set(s, j = paste0(TAGS[ti], v), value = MULT[[ti]] * s[[v]])

hr("1. 標本と節点の妥当性")
cat(sprintf("標本 %d行 / %d市町村 / %d年。HD35 平均 %.3f 日、中央値 %.0f、ゼロ率 %.1f%%\n",
            N, G, K, mean(s$h), median(s$h), 100 * mean(s$h == 0)))
cat(sprintf("節点 = %s 日（**事前指定。outline §7.3 が「ビンの切れ目に合わせる」と指定**）\n",
            paste(KNOT, collapse = ", ")))
seg <- c(0, KNOT, Inf)
# **`sg` は L85 で標準偏差スカラーに使っている。** 区間表は `segt` と別名にする
# （2026年11月29日の `/code-review` 所見6。T23 の所見10 で `G` → `CMB` と直したのと同じ罠：
#  PART 4 を PART 1 より前に動かした途端に `$ operator is invalid for atomic vectors` になる）。
segt <- rbindlist(lapply(seq_len(length(seg) - 1), function(m) {
  i <- s$h >= seg[m] & s$h < seg[m + 1]
  data.table(区間 = sprintf("[%g, %s)", seg[m],
                            if (is.infinite(seg[m+1])) "Inf" else seg[m+1]),
             n = sum(i), 標本比 = mean(i), 市町村数 = uniqueN(s$city_id[i]),
             年数 = uniqueN(s$gkey[i]), 平均h = mean(s$h[i]))
}))
print(segt[, .(区間, n, 標本比 = sprintf("%.1f%%", 100 * 標本比), 市町村数, 年数,
               平均h = round(平均h, 2))], row.names = FALSE)
cat(sprintf("\n→ **節点を4つ以上置く余地はない**（§7.3）。最上位区間 %s は %d行（%.1f%%）で、\n",
            segt[.N, 区間], segt[.N, n], 100 * segt[.N, 標本比]))
cat(sprintf("  これを割ると1区間が %d行程度になる。h は非負整数・中央値 %.0f・ゼロ率 %.1f%% である。\n",
            segt[.N, n] %/% 2, median(s$h), 100 * mean(s$h == 0)))
sv(segt, "t27_segments")

# =============================================================================
# 2. 5スペックと検算
# =============================================================================
ffe <- function(r) as.formula(sprintf("log_yield ~ %s | city_id + year",
                                      paste(r, collapse = " + ")))
R_pool <- c("h", "D", "G", "F_", lv, CTRL)
R_year <- c(satnm("h"), satnm("D"), satnm("G"), satnm("F_"), lv, CTRL)
R_quad <- c("h", "h2", "D", "D2", "G", "G2", "F_", "F2", lv, CTRL)
R_bin  <- c(binnm(""), binnm("c"), binnm("k"), binnm("f"), lv, CTRL)
R_spl  <- c(SPL, splnm("c"), splnm("k"), splnm("f"), lv, CTRL)
RSET <- list(pool = R_pool, year = R_year, bin = R_bin, quad = R_quad, spl = R_spl)
NMS <- c(pool = "(1) 線形プール", year = "(2) 年飽和・h線形【本番R3】",
         bin  = "(3a) 用量ビン", quad = "(3b) 二次", spl = "(3c) 区分線形スプライン")

MOD <- lapply(RSET, function(r) feols(ffe(r), s, cluster = ~city_id,
                                      fixef.rm = "none", ssc = ssc(K.fixef = "full"),
                                      warn = FALSE, notes = FALSE))

hr("2. 区分線形スプラインの係数")
cf <- coef(MOD$spl); sd_ <- se(MOD$spl)
spc <- rbindlist(lapply(c(SPL, splnm("c")), function(v) data.table(
  変数 = v, 係数 = unname(cf[v]), se = unname(sd_[v]),
  t = unname(cf[v] / sd_[v]))))
# **ラベルは KNOT から作る。** 節点の*位置*を変えたときに保存 CSV のラベルだけが
# 黙って古くなるのを防ぐ（2026年11月29日の `/code-review` 所見5。行数が変わる場合しか
# エラーにならないので、リテラルだと検出されない）。
spc[, 意味 := c(sprintf("h の勾配（[0, %g) 区間）", KNOT[1]),
                sprintf("%g日で折れる量", KNOT),
                sprintf("整備率交差の勾配（[0, %g)）", KNOT[1]),
                sprintf("同 %g日の折れ", KNOT))]
print(spc[, .(変数, 意味, 係数 = round(係数, 7), t = round(t, 2))], row.names = FALSE)
sv(spc, "t27_spline_coefs")

# ----- 非中心化と影響関数の素材（T23 と同一の作り）--------------------------
allv <- unique(c("log_yield", unlist(RSET)))
MM <- as.matrix(demean(s[, ..allv], s[, .(city_id, year)], tol = 1e-10, iter = 10000))
Yt <- MM[, "log_yield"]
cl <- as.integer(factor(s$city_id))

SP <- lapply(names(RSET), function(j) {
  Xt <- MM[, RSET[[j]], drop = FALSE]
  q  <- qr(Xt); b <- qr.coef(q, Yt); e <- qr.resid(q, Yt)
  kj <- ncol(Xt)
  # qr.coef / qr.resid は pivot を見るが **qr.R は見ない**（T23 の所見11）。
  stopifnot(q$rank == kj, identical(q$pivot, seq_len(kj)))
  ssc <- (N - 1) / (N - kj - K_FE) * G / (G - 1)
  list(nm = NMS[[j]], X = Xt, b = b, e = e, k = kj, ssc = ssc,
       Rinv = chol2inv(qr.R(q)), Sg = rowsum(Xt * e, cl))
})
names(SP) <- names(RSET)

hr("検算1：手組みの設計行列が fixest を再現するか")
qf <- function(j, a) { z <- drop(SP[[j]]$Rinv %*% a)
                       SP[[j]]$ssc * sum((SP[[j]]$Sg %*% z)^2) }
chk1 <- rbindlist(lapply(list(c("spl", "sp1"), c("spl", "sp2"), c("spl", "sp4"),
                              c("spl", "csp1"), c("spl", "csp4"),
                              c("pool", "D"), c("quad", "D2")), function(z) {
  j <- z[1]; v <- z[2]
  a <- as.numeric(RSET[[j]] == v); stopifnot(sum(a) == 1)
  data.table(スペック = j, 係数 = v, 手組み = sum(a * SP[[j]]$b),
             fixest = unname(coef(MOD[[j]])[v]),
             手組みse = sqrt(qf(j, a)), fixestse = unname(se(MOD[[j]])[v]))
}))
chk1[, `:=`(誤差_b = abs(手組み - fixest) / abs(fixest),
            誤差_se = abs(手組みse - fixestse) / fixestse)]
print(chk1[, .(スペック, 係数, 手組み = round(手組み, 7), fixest = round(fixest, 7),
               誤差_b = formatC(誤差_b, format = "e", digits = 1),
               誤差_se = formatC(誤差_se, format = "e", digits = 1))], row.names = FALSE)
stopifnot(all(chk1$誤差_b < 1e-8), all(chk1$誤差_se < 1e-8))
cat("→ **スプライン基底でも係数もクラスター se も一致する。**\n")
cat(sprintf("  ssc = (N-1)/(N-k-K_FE) * G/(G-1)：spl %.5f（k = %d）\n",
            SP$spl$ssc, SP$spl$k))

# ----- 検算2：恒等式と sum w（§7.3 の「恒等式も sum w=1 も生きる」の実体）----
hr("検算2：恒等式と重み合計（スプラインでも生きるか）")
# プール式の D を、スプライン飽和式の当てはめ値にぶつける（T18 の恒等式）。
# D = sum_m (sp_m * consol30) の線形結合なので、スプラインの列空間は D を含む。
Dt <- MM[, "D"]
Zt <- MM[, setdiff(R_pool, "D"), drop = FALSE]
qz <- qr(Zt); stopifnot(qz$rank == ncol(Zt))
Dtil <- qr.resid(qz, Dt)
den <- sum(Dtil^2)
dpool <- sum(Dtil * Yt) / den
stopifnot(abs(dpool - coef(MOD$pool)["D"]) < 1e-10)

# スプライン飽和式の当てはめ値に分解：D 方向（csp*）と汚染（sp*, ksp*, fsp*）
yhat_spl <- drop(SP$spl$X %*% SP$spl$b)
id_err <- abs(sum(Dtil * yhat_spl) / den - dpool)
grp <- list(主項_整備率 = splnm("c"), 汚染_h = SPL,
            汚染_coast = splnm("k"), 汚染_forest = splnm("f"),
            その他 = c(lv, CTRL))
cmp <- rbindlist(lapply(names(grp), function(g) {
  cols <- grp[[g]]
  data.table(成分 = g,
             寄与 = sum(Dtil * drop(SP$spl$X[, cols, drop = FALSE] %*%
                                      SP$spl$b[cols])) / den)
}))
cmp[, 比 := 寄与 / dpool]
print(cmp[, .(成分, 寄与 = round(寄与, 7), 比 = round(比, 3))], row.names = FALSE)
cat(sprintf("\n合計 %+.7f 対 delta_pool %+.7f（誤差 %.1e）\n",
            sum(cmp$寄与), dpool, abs(sum(cmp$寄与) - dpool)))
stopifnot(abs(sum(cmp$寄与) - dpool) < 1e-10, id_err < 1e-10)

# ----- 重みの不変量：何が 1 になるのか -------------------------------------
# **最初は sum_m w_m = 1 を期待したが、それは誤りである。**
# 年飽和では D = sum_t 1[t] D なので年別列は D の**分割**であり、だから
# sum_t w_t = 1 になる。スプライン基底はそうではない：
#     csp1 = h * consol30 = D そのもの
# なので D は4本の和ではなく**1本目に等しい**。したがって成り立つ不変量は
#     w(csp1) = 1、残りの3本は自由
# である（Dtil は Z に直交するので Dtil'D~ = Dtil'Dtil = den）。
wD <- vapply(splnm("c"), function(v) sum(Dtil * MM[, v]) / den, 0)
wtab <- data.table(基底 = splnm("c"), w = wD, delta_m = SP$spl$b[splnm("c")])
wtab[, 寄与 := w * delta_m]
print(wtab[, .(基底, w = round(w, 6), delta_m = round(delta_m, 7),
               寄与 = round(寄与, 7))], row.names = FALSE)
cat(sprintf("\nw(csp1) = %.12f（|誤差| %.1e）。sum_m w_m = %.4f で 1 ではない。\n",
            wD[["csp1"]], abs(wD[["csp1"]] - 1), sum(wD)))
stopifnot(abs(wD[["csp1"]] - 1) < 1e-9)
cat("→ **D = csp1 なので「D 方向の重み」は 1 本目に全部乗る。** 4本の和が 1 に\n")
cat("  なるわけではない（分割ではないので）。\n")

# ----- §7.3 の「sum_t w_t = 1 も生きる」の実体：年 x スプラインで確かめる ---
# §7.3 の主張は**年の分割**についてのものである。関数形をスプラインにしても
# 年別に飽和させれば sum_t w_{D,t} = 1 が保たれるか、を直接確かめる。
cat("\n--- 年 x スプライン飽和で sum_t w_{D,t} = 1 が保たれるか ---\n")
ysp <- character(0)
for (v in SPL) for (kk in keys) {
  n2 <- sprintf("Y_%s_%s", v, kk)
  set(s, j = n2, value = s[[v]] * s$consol30 * as.integer(s$gkey == kk))
  ysp <- c(ysp, n2)
}
R_ysp <- c(ysp, SPL, splnm("k"), splnm("f"), lv, CTRL)
MM2 <- as.matrix(demean(s[, unique(c("log_yield", R_ysp)), with = FALSE],
                        s[, .(city_id, year)], tol = 1e-10, iter = 10000))
X2 <- MM2[, R_ysp, drop = FALSE]
q2 <- qr(X2)
cat(sprintf("列 %d 本、rank %d（%s）\n", ncol(X2), q2$rank,
            if (q2$rank == ncol(X2)) "フルランク" else "**ランク落ち：疎な年x区間セルがある**"))
# D 方向の重みは「年 t の 1 本目（Y_sp1_t）」に乗る。これの合計が 1 になるはず。
w1 <- vapply(sprintf("Y_sp1_%s", keys), function(v) sum(Dtil * MM2[, v]) / den, 0)
cat(sprintf("sum_t w(Y_sp1_t) = %.12f（|誤差| %.1e）\n", sum(w1), abs(sum(w1) - 1)))
stopifnot(abs(sum(w1) - 1) < 1e-9)
# **この等式は落ちない。** sum_t Y_sp1_t == D が恒等的に成り立ち、Dtil は FE の張る空間に
# 直交するので、sum_t w(Y_sp1_t) = Dtil'Dtil/den = 1 は**節点の位置・ランク・ペナルティの
# 有無に関係なく真**である。したがって上の stopifnot は「スプラインでも sum w = 1 が生きる」
# ことの証拠ではなく、恒等式の確認にすぎない（2026年11月29日の `/code-review` 所見4）。
cat(sprintf("  （sum_t Y_sp1_t == D の最大乖離 %.1e。**これが 0 なら sum_t w = 1 は射影の\n",
            max(abs(rowSums(as.matrix(s[, sprintf("Y_sp1_%s", keys), with = FALSE])) - s$D))))
cat("   性質から自動的に成り立つので、この等式自体は何も検証していない。**）\n")
# §7.3 が licence したいのは「重み x 係数」の読みで、それは b が識別されるときだけ成り立つ。
# だから結論はランク条件でゲートする。
if (q2$rank == ncol(X2)) {
  cat("→ **節点を固定すれば、関数形をスプラインにしても年の分割 sum_t w_t = 1 は生き、\n")
  cat("  b が識別されるので「重み x 係数」として読める。** これが §7.3 の「恒等式も\n")
  cat("  sum w = 1 も生きる」の実体である。ペナルティを入れると b がデータ依存の縮小を\n")
  cat("  受けるので、等式自体は残るが**b が『その年の係数』でなくなり読みが壊れる。**\n")
} else {
  cat(sprintf("→ **この標本では年 x スプラインはランク落ちする（%d列 / rank %d、%d本落ち）。**\n",
              ncol(X2), q2$rank, ncol(X2) - q2$rank))
  cat("  sum_t w(Y_sp1_t) = 1 は上の恒等式から自動的に成り立つが、**b が識別されないので\n")
  cat("  「重み x 係数」の読みは成り立たない。** §7.3 の「sum w = 1 も生きる」は形式的には\n")
  cat("  正しいが、**この標本では年別の用量反応曲線としては読めない**（= §0.6）。\n")
  cat("  なおペナルティを入れると b がデータ依存の縮小を受けるので、フルランクであっても\n")
  cat("  **b が『その年の係数』でなくなり、重み x 係数の読みが壊れる。**\n")
}
sv(rbind(cmp[, .(項目 = 成分, 値 = 寄与, 比)],
         data.table(項目 = "delta_pool", 値 = dpool, 比 = 1),
         data.table(項目 = "恒等式の誤差", 値 = id_err, 比 = NA_real_),
         data.table(項目 = "w(csp1) - 1", 値 = abs(wD[["csp1"]] - 1), 比 = NA_real_),
         data.table(項目 = "sum_t w(Y_sp1_t) - 1", 値 = abs(sum(w1) - 1), 比 = NA_real_)),
   "t27_identity")
sv(wtab, "t27_weights")

# =============================================================================
# 3. theta_Q(Delta) をスプラインで評価する
# =============================================================================
arows <- function(j, Dl) {
  A <- matrix(0, N, length(RSET[[j]]), dimnames = list(NULL, RSET[[j]]))
  put <- function(nm, val) A[, nm] <<- val
  if (j == "pool") {
    put("h", Dl); put("D", Dl * s$consol30); put("G", Dl * s$coast); put("F_", Dl * s$forest)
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
    put("h", Dl); put("h2", dh2)
    put("D", Dl * s$consol30); put("D2", dh2 * s$consol30)
    put("G", Dl * s$coast);    put("G2", dh2 * s$coast)
    put("F_", Dl * s$forest);  put("F2", dh2 * s$forest)
  } else if (j == "bin") {
    b_from <- as.character(s$hb)
    b_to   <- as.character(cut(s$h + Dl, breaks = BRK, labels = BLAB))
    for (b in BNZ) {
      ind <- as.integer(b_to == b) - as.integer(b_from == b)
      A[, paste0("B_",  b)] <- ind
      A[, paste0("Bc_", b)] <- ind * s$consol30
      A[, paste0("Bk_", b)] <- ind * s$coast
      A[, paste0("Bf_", b)] <- ind * s$forest
    }
  } else if (j == "spl") {
    # 基底の**差**を取るだけ。sp1 は Dl、sp_{m+1} は (h+Dl-k)+ - (h-k)+
    dsp <- cbind(rep(Dl, N),
                 vapply(KNOT, function(kk)
                   pmax(s$h + Dl - kk, 0) - pmax(s$h - kk, 0), numeric(N)))
    colnames(dsp) <- SPL
    for (v in SPL) {
      A[, v] <- dsp[, v]
      A[, paste0("c", v)] <- dsp[, v] * s$consol30
      A[, paste0("k", v)] <- dsp[, v] * s$coast
      A[, paste0("f", v)] <- dsp[, v] * s$forest
    }
  }
  A
}
stopifnot(all(paste0("S_F__", keys) %in% RSET$year))

hbar <- s[, .(m = mean(h)), by = gkey][order(gkey)]
top5 <- hbar[order(-m)][seq_len(NTOP), sort(gkey)]
QS <- list(Q_hist = rep(TRUE, N), Q_2010 = s$gkey == "2010",
           Q_top5 = s$gkey %in% top5)

JS <- names(RSET)
theta_one <- function(q, Dl) {
  i <- QS[[q]]
  A <- lapply(JS, function(j) colMeans(arows(j, Dl)[i, , drop = FALSE]))
  names(A) <- JS
  th <- vapply(JS, function(j) sum(A[[j]] * SP[[j]]$b), 0)
  U <- vapply(JS, function(j) drop(SP[[j]]$Sg %*% drop(SP[[j]]$Rinv %*% A[[j]])), numeric(G))
  sc <- vapply(JS, function(j) sqrt(SP[[j]]$ssc), 0)
  V <- crossprod(U) * outer(sc, sc)
  dimnames(V) <- list(JS, JS)
  list(theta = th, V = V, a = A)
}

hr("3. theta_Q(Delta)：予測対数収量変化（％表示）。スプラインを4本目に入れる")
TH <- list()
for (q in names(QS)) for (Dl in DELTAS) TH[[paste(q, Dl)]] <- theta_one(q, Dl)
TT <- rbindlist(lapply(names(QS), function(q) rbindlist(lapply(DELTAS, function(Dl) {
  r <- TH[[paste(q, Dl)]]; sdv <- sqrt(diag(r$V))
  rbindlist(lapply(JS, function(j) data.table(
    Q = q, Delta = Dl, spec = NMS[[j]], key_ = j, theta = r$theta[[j]], se = sdv[[j]],
    t = r$theta[[j]] / sdv[[j]],
    lo = r$theta[[j]] - 1.96 * sdv[[j]], hi = r$theta[[j]] + 1.96 * sdv[[j]])))
}))))
for (q in names(QS)) {
  cat(sprintf("\n--- %s（Delta = %d）---\n", q, DMAIN))
  print(TT[Q == q & Delta == DMAIN,
           .(spec, theta = pct(theta), se = pct(se, 4), t = round(t, 2),
             `95%CI` = sprintf("[%s, %s]", pct(lo), pct(hi)))], row.names = FALSE)
}
sv(TT, "t27_theta")

# --- スプラインは T23 の結論を変えるか -------------------------------------
hr("3b. スプラインは T23 の「関数形の誤り」の結論を変えるか")
# T23：(theta^year - theta^dose) を「関数形の誤り」と呼び、dose は bin と quad の2通り。
# スプラインを3通り目として同じ形で出す。同時共分散を使う（T23 の所見1-2）。
# T23 と同じ3項分解にする：
#   総誤差       = theta^pool - theta^dose
#   集約の誤り   = theta^pool - theta^year   （RQ3。用量の取り方に依らない）
#   関数形の誤り = theta^year - theta^dose   （RQ1）
lin <- function(r, w) { nmj <- names(w)
  est <- sum(w * r$theta[nmj]); v <- r$V[nmj, nmj]
  sdv <- sqrt(drop(t(w) %*% v %*% w))
  c(est = est, se = sdv) }
gp <- rbindlist(lapply(names(QS), function(q) {
  r <- TH[[paste(q, DMAIN)]]
  rbindlist(lapply(c("bin", "quad", "spl"), function(j) {
    W <- list(総誤差 = setNames(c(1, -1), c("pool", j)),
              集約の誤り = setNames(c(1, -1), c("pool", "year")),
              関数形の誤り = setNames(c(1, -1), c("year", j)))
    rbindlist(lapply(names(W), function(tm) { z <- lin(r, W[[tm]])
      data.table(Q = q, 用量 = j, 項 = tm, 値 = z[["est"]], se = z[["se"]],
                 t = z[["est"]] / z[["se"]],
                 lo = z[["est"]] - 1.96 * z[["se"]],
                 hi = z[["est"]] + 1.96 * z[["se"]]) })) })) }))
print(gp[, .(Q, 用量, 項, 値 = pct(値), se = pct(se, 4), t = round(t, 2),
             `95%CI` = sprintf("[%s, %s]", pct(lo), pct(hi)),
             判定 = ifelse(abs(t) > 1.96, "**有意**", "非有意"))], row.names = FALSE)
cat("\n--- 関数形の誤りだけを3形で並べる（T23 の結論が形に依存するか）---\n")
ff <- dcast(gp[項 == "関数形の誤り"], Q ~ 用量, value.var = c("値", "t"))
ff <- merge(ff, gp[項 == "集約の誤り" & 用量 == "bin", .(Q, 集約 = 値)], by = "Q")
print(ff[, .(Q, bin = pct(値_bin), t_bin = round(t_bin, 2),
             quad = pct(値_quad), t_quad = round(t_quad, 2),
             spl = pct(値_spl), t_spl = round(t_spl, 2),
             集約 = pct(集約))],
      row.names = FALSE)
# **帰属は gp から導く。** 節点や BRK を動かした感応性タスク（§3.2）では有意になる形が
# 変わりうるので、「いずれもビンである」をリテラルで書くと数えた件数と矛盾した文が出る
# （2026年11月29日の `/code-review` 所見3）。
ffd <- gp[項 == "関数形の誤り"]
nall <- nrow(ffd); nsig <- ffd[abs(t) > 1.96, .N]
sig_j <- ffd[abs(t) > 1.96, sort(unique(用量))]
ns_j  <- setdiff(c("bin", "quad", "spl"), sig_j)
JLAB <- c(bin = "用量ビン", quad = "二次", spl = "区分線形スプライン")
cat(sprintf("\n→ **関数形の誤りが有意なのは %d通り（3形 x %dQ）のうち %d通りだけ**で、\n",
            nall, length(QS), nsig))
if (nsig == 0) {
  cat("  **どの形・どの Q でも有意にならない。**\n")
} else {
  cat(sprintf("  %s%s**である。%s\n",
              if (length(sig_j) == 1) "いずれも**" else "有意になる形は**",
              paste(JLAB[sig_j], collapse = "・"),
              if (length(ns_j) == 0) "" else
                sprintf("**%sではどの Q でも非有意になる。**",
                        paste(JLAB[ns_j], collapse = "と"))))
}
cat("  T23 が「関数形の誤りが集約の誤りを支配する」と書けたのは用量ビンを使ったからで、\n")
cat(sprintf("  **許容される3形のうち %d形ではその支配が出ない。**\n", length(ns_j)))
sv(gp, "t27_funcform_gap")

# =============================================================================
# 4. dm/dh の区間別勾配と符号反転点
# =============================================================================
hr("4. dm/dh の区間別勾配（整備率の効果 d^2m/dh dc）と符号反転点")
# スプラインでは区間 m の勾配は sum_{j<=m} b_j。整備率方向も同様。
bsp <- SP$spl$b
cum <- function(pre) {
  v <- bsp[paste0(pre, SPL)]
  cumsum(v)
}
# **cum("") はスプライン主効果だけの累積和＝修飾変数がすべて 0 の自治体の勾配である。**
# coast・forest は市町村単位で平均0に標準化してあるので落としてもほぼ無害だが、
# **consol30 は生のままで標本平均が 0.367 ある**ので、cum("") は代表的な自治体の勾配では
# ない。両方並べる（2026年11月29日の `/code-review` 所見2。修飾=0 だけ見ると最上位区間の
# 符号を取り違える）。
mbar <- c(c = mean(s$consol30), k = mean(s$coast), f = mean(s$forest))
cat(sprintf("修飾変数の標本平均：consol30 %.4f、coast %.4f、forest %.4f\n",
            mbar[["c"]], mbar[["k"]], mbar[["f"]]))
gr <- data.table(区間 = segt$区間, n = segt$n,
                 `dm/dh (修飾=0)` = cum(""),
                 `dm/dh (標本平均)` = cum("") + mbar[["c"]] * cum("c") +
                                      mbar[["k"]] * cum("k") + mbar[["f"]] * cum("f"),
                 `d2m/dh dc` = cum("c"),
                 `d2m/dh dcoast` = cum("k"), `d2m/dh dforest` = cum("f"))
print(gr[, .(区間, n, `dm/dh (修飾=0)` = round(`dm/dh (修飾=0)`, 7),
             `dm/dh (標本平均)` = round(`dm/dh (標本平均)`, 7),
             `d2m/dh dc` = round(`d2m/dh dc`, 7),
             `d2m/dh dcoast` = round(`d2m/dh dcoast`, 7))], row.names = FALSE)
g0 <- gr$`dm/dh (修飾=0)`; gm <- gr$`dm/dh (標本平均)`; nL <- length(g0)
cat(sprintf("\n→ 最上位区間 %s の dm/dh：修飾=0 で %+.5f、標本平均で %+.5f。\n",
            segt[.N, 区間], g0[nL], gm[nL]))
cat(sprintf("  %s\n", if (sign(g0[nL]) != sign(gm[nL]))
  sprintf("**符号が変わる。「最上位区間で平ら／被害が飽和」は修飾=0 の読みにすぎず、標本平均では %s。**",
          if (gm[nL] > 0) "最上位区間が正（しかも全区間で最大の正値）になる" else "負のまま大きい")
  else "**符号は変わらない。**"))
cat(sprintf("  標本平均での4区間：%s\n",
            paste(sprintf("%+.5f", gm), collapse = ", ")))
sv(gr, "t27_gradients")

# 整備率方向の符号反転：区間ごとの cumsum の符号が変わるところ
dc <- cum("c")
flip <- which(diff(sign(dc)) != 0)
cat("\n")
if (length(flip) == 0) {
  cat(sprintf("→ **整備率方向の勾配 d2m/dh dc は全区間で符号が変わらない**（%s）。\n",
              paste(sprintf("%+.2e", dc), collapse = ", ")))
} else {
  for (m in flip) {
    # 区間 m の内部で線形に 0 を横切るのではなく、区間境界で折れるので境界を示す
    cat(sprintf("→ **符号が %s から %s に変わるのは節点 %g 日**（区間 %s と %s の境）。\n",
                if (dc[m] > 0) "正" else "負", if (dc[m+1] > 0) "正" else "負",
                KNOT[m], gr$区間[m], gr$区間[m+1]))
  }
}
cat(sprintf("  二次では符号反転点 h* = 5.62日（outline §7.3）。スプラインの節点は %s 日なので、\n",
            paste(KNOT, collapse = "/")))
cat("  **節点の置き方が反転点の解像度の上限を決める**（連続値としては出ない）。\n")

# =============================================================================
# 5. 節点は要るのか（線形で足りるかの検定）
# =============================================================================
hr("5. 節点は要るのか：スプライン項の同時ゼロ検定")
wald <- function(m, nms) {
  b <- coef(m); V <- vcov(m)
  stopifnot(all(nms %in% names(b)))
  R <- matrix(0, length(nms), length(b))
  for (j in seq_along(nms)) R[j, match(nms[j], names(b))] <- 1
  Rb <- R %*% b; c2 <- drop(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb)
  k <- length(nms)
  data.table(自由度 = k, chi2 = c2, p_chi2 = pchisq(c2, k, lower.tail = FALSE),
             F値 = c2 / k, p_F = pf(c2 / k, k, G - 1, lower.tail = FALSE))
}
KNOTV <- SPL[-1]                       # sp2, sp3, sp4（折れの量）
WT <- rbindlist(list(
  cbind(検定 = sprintf("折れ %d本すべて = 0（h 主効果方向）", length(KNOTV)),
        wald(MOD$spl, KNOTV)),
  cbind(検定 = sprintf("折れ %d本すべて = 0（**整備率方向**）", length(KNOTV)),
        wald(MOD$spl, paste0("c", KNOTV))),
  cbind(検定 = sprintf("折れ %d本すべて = 0（coast 方向）", length(KNOTV)),
        wald(MOD$spl, paste0("k", KNOTV))),
  cbind(検定 = sprintf("折れ %d本すべて = 0（forest 方向）", length(KNOTV)),
        wald(MOD$spl, paste0("f", KNOTV))),
  cbind(検定 = sprintf("折れ %d本すべて = 0（**線形で足りるか**）", 4 * length(KNOTV)),
        wald(MOD$spl, c(KNOTV, paste0("c", KNOTV), paste0("k", KNOTV),
                        paste0("f", KNOTV))))))
print(WT[, .(検定, 自由度, chi2 = round(chi2, 2), p_chi2 = round(p_chi2, 4),
             F値 = round(F値, 2), p_F = round(p_F, 4),
             判定 = ifelse(p_F < 0.05, "**棄却**", "棄却されない"))], row.names = FALSE)
sv(WT, "t27_knot_tests")

# =============================================================================
# 6. スプラインは二次とビンのどちらに近いか
# =============================================================================
hr("6. スプラインは二次とビンのどちらに近いか")
# 入れ子ではないので検定にならない。theta の距離と、当てはめ値の相関で見る。
fitv <- vapply(JS, function(j) drop(SP[[j]]$X %*% SP[[j]]$b), numeric(N))
cm <- cor(fitv[, c("year", "bin", "quad", "spl")])
cat("当てはめ値の相関（FE 除去後、**全項**）：\n")
print(round(cm, 4))
cat("  ↑ lv（年 x 修飾 69本）と CTRL は**全スペックが共有する**ので、この相関は\n")
cat("  共通成分で上げ底されている。**関数形の形の近さは熱ブロックだけで測る**\n")
cat("  （2026年11月29日の `/code-review` 所見7）。\n")
hcol <- lapply(RSET, function(r) setdiff(r, c(lv, CTRL)))
fith <- vapply(JS, function(j) drop(SP[[j]]$X[, hcol[[j]], drop = FALSE] %*%
                                      SP[[j]]$b[hcol[[j]]]), numeric(N))
cmh <- cor(fith[, c("year", "bin", "quad", "spl")])
cat("\n当てはめ値の相関（**熱ブロックのみ**。lv・CTRL を除く。こちらを読む）：\n")
print(round(cmh, 4))
cat(sprintf("\n→ 熱ブロックで spl–quad %.4f 対 spl–bin %.4f（差 %.4f）。全項では %.4f 対 %.4f（差 %.4f）。\n",
            cmh["spl", "quad"], cmh["spl", "bin"], cmh["spl", "quad"] - cmh["spl", "bin"],
            cm["spl", "quad"], cm["spl", "bin"], cm["spl", "quad"] - cm["spl", "bin"]))
dd <- rbindlist(lapply(names(QS), function(q) {
  th <- TH[[paste(q, DMAIN)]]$theta
  data.table(Q = q,
             `|spl - bin|` = abs(th[["spl"]] - th[["bin"]]),
             `|spl - quad|` = abs(th[["spl"]] - th[["quad"]]),
             `|spl - year|` = abs(th[["spl"]] - th[["year"]]),
             近いのは = if (abs(th[["spl"]] - th[["bin"]]) <
                            abs(th[["spl"]] - th[["quad"]])) "ビン" else "二次")
}))
cat("\ntheta_Q(3) の距離（％pt）：\n")
print(dd[, .(Q, `|spl - bin|` = pct(`|spl - bin|`), `|spl - quad|` = pct(`|spl - quad|`),
             `|spl - year|` = pct(`|spl - year|`), 近いのは)], row.names = FALSE)
sv(dd, "t27_distance")
sv(as.data.table(cm, keep.rownames = "spec"), "t27_fit_cor")
sv(as.data.table(cmh, keep.rownames = "spec"), "t27_fit_cor_heat")

hr("検算まとめ")
cat(sprintf("検算1 手組み vs fixest：係数 最大 %.1e、se 最大 %.1e（7本）\n",
            max(chk1$誤差_b), max(chk1$誤差_se)))
cat(sprintf("検算2 恒等式の誤差 %.1e、|w(csp1) - 1| %.1e、|sum_t w(Y_sp1_t) - 1| %.1e\n",
            id_err, abs(wD[["csp1"]] - 1), abs(sum(w1) - 1)))
cat(sprintf("検算3 プール式の D が fixest と一致：%.1e\n",
            abs(dpool - coef(MOD$pool)["D"])))
# 検算4：theta の対角と、スプライン単独の線形結合の se の整合性。
# **これは独立経路ではない。** qf("spl", a4) は ssc * sum((Sg %*% (Rinv %*% a4))^2) に
# 展開され、TH[[...]]$V["spl","spl"] も同じ Rinv・Sg・ssc から同じ式で作られる。だから
# 誤差が 1e-17 ではなく**リテラルに 0.0e+00** になる。Rinv の行が置換されていても
# （T23 所見11 が guard を足した失敗）、ssc が誤った K_FE を使っていても、両辺が同じだけ
# 狂うので落ちない。**独立な裏づけは検算5 が与える**（2026年11月29日の `/code-review` 所見1）。
a4 <- TH[[paste("Q_hist", DMAIN)]]$a$spl
se4 <- sqrt(qf("spl", a4))
se4b <- sqrt(TH[[paste("Q_hist", DMAIN)]]$V["spl", "spl"])
cat(sprintf("検算4 theta^spl の se：qf 経路 %.9f 対 V の対角 %.9f（誤差 %.1e）\n",
            se4b, se4, abs(se4b - se4)))
cat("  ↑ **同一式の整合性確認であって独立検証ではない**（誤差が 0.0e+00 なのがその証拠）。\n")
stopifnot(abs(se4b - se4) < 1e-12)

# 検算5：**独立経路。** fixest 自身の coef / vcov から theta と se を組み直す。
# 手組み（qr + 積み上げ sandwich）とは Rinv も Sg も ssc も共有しないので、スプラインの
# theta と se をここではじめて独立に裏づける。**T23 の検算5 を復活させたもの**（T27 初版は
# これを落としていたため、新しい spl の theta と se だけ独立検証がなかった。検算1 は
# 単一係数7本しか見ておらず、arows ベースの線形結合は通っていない）。
chk5 <- rbindlist(lapply(names(QS), function(q) rbindlist(lapply(DELTAS, function(Dl) {
  i <- QS[[q]]; r <- TH[[paste(q, Dl)]]
  rbindlist(lapply(JS, function(j) {
    a  <- colMeans(arows(j, Dl)[i, , drop = FALSE]); nm <- names(a)
    cf <- coef(MOD[[j]]); V <- vcov(MOD[[j]])
    stopifnot(all(nm %in% names(cf)), all(nm %in% rownames(V)))
    th_f <- sum(a * cf[nm]); se_f <- sqrt(drop(t(a) %*% V[nm, nm] %*% a))
    data.table(Q = q, Delta = Dl, spec = j, theta_fixest = th_f,
               theta_hand = r$theta[[j]], se_fixest = se_f,
               se_hand = sqrt(diag(r$V))[[j]],
               err_th = abs(th_f - r$theta[[j]]) / pmax(abs(th_f), 1e-12),
               err_se = abs(se_f - sqrt(diag(r$V))[[j]]) / se_f)
  }))
}))))
cat(sprintf("検算5 **独立経路**（fixest の coef/vcov から組み直す。%d通り）：\n", nrow(chk5)))
cat(sprintf("  全スペック：theta の相対誤差 最大 %.1e、se の相対誤差 最大 %.1e\n",
            max(chk5$err_th), max(chk5$err_se)))
cat(sprintf("  **spl のみ：theta %.1e、se %.1e**\n",
            max(chk5[spec == "spl", err_th]), max(chk5[spec == "spl", err_se])))
stopifnot(max(chk5$err_th) < 1e-9, max(chk5$err_se) < 1e-8)
cat("  → **スプラインの theta と se が、Rinv・Sg・ssc を共有しない経路で裏づけられた。**\n")
sv(chk5, "t27_check5")
cat("\n完了。\n")
