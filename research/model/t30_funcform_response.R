# =============================================================================
# T30: 関数形ごとの用量反応曲線 —— 線形プール / 二次 / 用量ビン / スプライン
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t30_funcform_response.R
#
# 入力 : research/model/kanto_panel_2000_2023.csv
#        results/city_coastdist.csv / city_forest.csv
#        research/model/output/{t22_curvature,t23_bin_coefs,t27_gradients,t27_theta}.csv
#          （検算2–5 の基準値。**4本とも無いと落ちる**）
# 出力 : research/model/output/t30_{curve,support,checks,segments}.csv
#        research/slides/figs/fig_t30_funcform.png
#
# -----------------------------------------------------------------------------
# 何のための図か
# -----------------------------------------------------------------------------
# RQ1（被害は曝露水準に対して非線形か）の4つの関数形を、**同一標本・同一評価点で
# 1枚に重ねて見る**ためのもの。既存の図は theta_Q（+3日シナリオの要約値）か
# 区間別の勾配表で、**m(h) そのものを並べた図が無い**。
#
# 描くのは
#     m(h) - m(0)  ... HD35 が 0 日から h 日になったときの予測対数収量変化
# で、評価点は**修飾変数を標本平均に固定**する（consol30・coast・forest）。
#
# **4形すべてが m(0) = 0 を構造的に満たす**ので、曲線は直接比較できる:
#   線形プール・二次  h の項に定数項が無い
#   用量ビン          b0（h = 0）が参照カテゴリ
#   スプライン        基底 s_m(h) が h = 0 で全部 0
#
# -----------------------------------------------------------------------------
# 評価点を書かずに引いてはいけない（outline §10。T27 所見7）
# -----------------------------------------------------------------------------
# dm/dh は修飾変数の評価点で**符号が変わる**。スプラインの最上位区間は
# 修飾 = 0 で -0.00029、標本平均で +0.00114 である（`t27_gradients.csv`）。
# したがって本図は**標本平均での曲線であることを図中に書く**。修飾 = 0 の曲線は
# CSV に併せて出すが、図には重ねない（4形 × 2評価点は読めない）。
#
# -----------------------------------------------------------------------------
# 推定は何も新しくしない
# -----------------------------------------------------------------------------
# 4スペックは T27 の RSET と**同一**で、m(h) は所与の (h, c, k, f) に対して
# **係数の固定重み線形結合**である。したがって点推定・se・CI は各スペック自身の
# クラスター VCV から直接出る（T23・T27 と同じ機械）。**形をまたぐ差は取らない**
# ので、スペック間の共分散は要らない（T28 所見1 の制限と同じ理由で、
# 「A形とB形は有意に違う」は**書けない**）。
#
# 検算は4本すべて**既にコミットされている出力との突き合わせ**で、
# スペックの作りがずれていれば落ちる（T28 §3-6 の規律：落ちうる検算にする）。
# =============================================================================

suppressMessages({
  library(fixest)
  library(data.table)
  library(ggplot2)
  library(cowplot)
})
setFixest_notes(FALSE)

pk <- function(x) x[file.exists(x)][1]
PANEL <- pk(c("research/model/kanto_panel_2000_2023.csv",
              "Yield_Climate/research/model/kanto_panel_2000_2023.csv"))
CD <- pk(c("results/city_coastdist.csv", "Yield_Climate/results/city_coastdist.csv"))
FR <- pk(c("results/city_forest.csv",    "Yield_Climate/results/city_forest.csv"))
stopifnot(!is.na(PANEL), !is.na(CD), !is.na(FR))
OUT  <- file.path(dirname(PANEL), "output")
FIGS <- file.path(dirname(dirname(PANEL)), "slides", "figs")
stopifnot(dir.exists(OUT))
dir.create(FIGS, showWarnings = FALSE, recursive = TRUE)

CTRL <- c("GSR_78", "APCP_78")
HEAT <- "obs_HD35"
BRK  <- c(-1, 0, 2, 5, 10, Inf)   # T22・T23・T27・T28(A) と同一
BLAB <- c("b0", "b1_2", "b3_5", "b6_10", "b11p")
KNOT <- c(3, 6, 11)               # outline §7.3 の事前指定
HMAX <- 20                        # 標本の 99% が 20.17 日以下（§4 で検証する）
HP95 <- 13                        # 標本の 95 分位（図ではここから上を淡く落とす。同上）
CRIT <- 1.96                      # T23・T27・T28 と同一
XLIM <- c(-0.6, HMAX + 7.2)       # 上下パネルで共有する x 範囲（棒の半幅ぶん左に出す）

sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }
hr <- function(t) cat("\n", strrep("=", 78), "\n", t, "\n", strrep("=", 78), "\n", sep = "")

# =============================================================================
# 1. 標本（T20–T28 と同一の作り方）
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
N <- nrow(s); G <- uniqueN(s$city_id)

lv <- character(0)
for (v in c("consol30", "coast", "forest")) for (k in keys[-1]) {
  n <- sprintf("L%s_%s", v, k); set(s, j = n, value = s[[v]] * as.integer(s$gkey == k))
  lv <- c(lv, n)
}
s[, hb := cut(h, breaks = BRK, labels = BLAB)]
BNZ  <- BLAB[-1]
TAGS <- c("", "c", "k", "f")
MULT <- list(rep(1, N), s$consol30, s$coast, s$forest)
for (ti in seq_along(TAGS)) for (b in BNZ)
  set(s, j = paste0("B", TAGS[ti], "_", b),
      value = MULT[[ti]] * as.integer(as.character(s$hb) == b))

SPL <- c("sp1", sprintf("sp%d", seq_along(KNOT) + 1))
set(s, j = "sp1", value = s$h)
for (m in seq_along(KNOT))
  set(s, j = sprintf("sp%d", m + 1), value = pmax(s$h - KNOT[m], 0))
for (ti in seq_along(TAGS)) if (TAGS[ti] != "") for (v in SPL)
  set(s, j = paste0(TAGS[ti], v), value = MULT[[ti]] * s[[v]])

# ----- 評価点 ---------------------------------------------------------------
# coast・forest は**市町村のユニーク集合**で標準化しているので、パネル行で取った
# 平均はちょうど 0 にはならない。実際の値を使う（0 と決め打ちしない）。
EV <- list(
  `標本平均` = c(c = mean(s$consol30), k = mean(s$coast), f = mean(s$forest)),
  `修飾ゼロ` = c(c = 0, k = 0, f = 0))

hr("1. 標本と評価点")
cat(sprintf("標本 %d行 / %d市町村 / %d年。HD35 平均 %.3f 日、中央値 %.0f、ゼロ率 %.1f%%\n",
            N, G, K, mean(s$h), median(s$h), 100 * mean(s$h == 0)))
cat(sprintf("評価点（標本平均）: consol30 %.4f ／ coast %+.4f ／ forest %+.4f（後2つは標準化済み）\n",
            EV$`標本平均`[["c"]], EV$`標本平均`[["k"]], EV$`標本平均`[["f"]]))
cat(sprintf("図の x 範囲 0–%d 日（標本の %.1f%% をカバー）。%d 日超は %.1f%%\n",
            HMAX, 100 * mean(s$h <= HMAX), HP95, 100 * mean(s$h > HP95)))

# **HMAX・HP95 は固定値なので、データが入れ替わると黙って嘘になる**（T27 所見5 の
# 「ラベルだけが古くなる」と同じ罠）。注記を印字するだけでなく**データに当てて落とす**。
q95 <- as.numeric(quantile(s$h, 0.95, names = FALSE))
if (abs(q95 - HP95) > 1)
  stop(sprintf("HP95 = %g が標本の95分位 %g からずれた（パネルが更新された？）", HP95, q95))
if (mean(s$h <= HMAX) < 0.98)
  stop(sprintf("HMAX = %g の被覆が %.3f に落ちた（描画範囲を見直すこと）",
               HMAX, mean(s$h <= HMAX)))
cat(sprintf("  （検証：95分位 = %g 日、0–%d 日の被覆 = %.3f）\n",
            q95, HMAX, mean(s$h <= HMAX)))

# =============================================================================
# 2. 4スペック（T27 の RSET と同一）
# =============================================================================
ffe <- function(r) as.formula(sprintf("log_yield ~ %s | city_id + year",
                                      paste(r, collapse = " + ")))
binnm <- function(tag) paste0("B", tag, "_", BNZ)
splnm <- function(tag) paste0(tag, SPL)
R_pool <- c("h", "D", "G", "F_", lv, CTRL)
R_quad <- c("h", "h2", "D", "D2", "G", "G2", "F_", "F2", lv, CTRL)
R_bin  <- c(binnm(""), binnm("c"), binnm("k"), binnm("f"), lv, CTRL)
R_spl  <- c(SPL, splnm("c"), splnm("k"), splnm("f"), lv, CTRL)
RSET <- list(pool = R_pool, quad = R_quad, bin = R_bin, spl = R_spl)
NMS  <- c(pool = "線形プール（報告式）", quad = "二次",
          bin = "用量ビン", spl = "スプライン")

MOD <- lapply(RSET, function(r) feols(ffe(r), s, cluster = ~city_id,
                                      fixef.rm = "none", ssc = ssc(K.fixef = "full"),
                                      warn = FALSE, notes = FALSE))
VC  <- lapply(names(RSET), function(j) vcov(MOD[[j]], cluster = ~city_id))
names(VC) <- names(RSET)
for (j in names(RSET)) stopifnot(identical(names(coef(MOD[[j]])), RSET[[j]]))

# =============================================================================
# 3. m(h) - m(0) の荷重ベクトル
# -----------------------------------------------------------------------------
# h を含まない回帰子（lv・CTRL）は m(h) - m(0) で打ち消えるので荷重 0。
# =============================================================================
load_vec <- function(j, h, ev) {
  a <- setNames(numeric(length(RSET[[j]])), RSET[[j]])
  cc <- ev[["c"]]; kk <- ev[["k"]]; ff <- ev[["f"]]
  if (j == "pool") {
    a[c("h", "D", "G", "F_")] <- h * c(1, cc, kk, ff)
  } else if (j == "quad") {
    a[c("h", "D", "G", "F_")]      <- h      * c(1, cc, kk, ff)
    a[c("h2", "D2", "G2", "F2")]   <- h^2    * c(1, cc, kk, ff)
  } else if (j == "bin") {
    b <- as.character(cut(h, breaks = BRK, labels = BLAB))
    if (b != "b0") a[paste0(c("B_", "Bc_", "Bk_", "Bf_"), b)] <- c(1, cc, kk, ff)
  } else if (j == "spl") {
    sb <- c(h, pmax(h - KNOT, 0))
    for (m in seq_along(SPL)) a[paste0(c("", "c", "k", "f"), SPL[m])] <- sb[m] * c(1, cc, kk, ff)
  }
  a
}
mh <- function(j, h, ev) {
  a <- load_vec(j, h, ev)
  e <- sum(a * coef(MOD[[j]])); v <- drop(t(a) %*% VC[[j]] %*% a)
  c(est = e, se = sqrt(max(v, 0)))
}

HGRID <- sort(unique(c(seq(0, HMAX, by = 0.25), KNOT, KNOT - 1e-9, 1, 2, 5, 10, HP95)))
HGRID <- HGRID[HGRID >= 0 & HGRID <= HMAX]
cur <- rbindlist(lapply(names(EV), function(en) rbindlist(lapply(names(RSET), function(j)
  rbindlist(lapply(HGRID, function(h) {
    z <- mh(j, h, EV[[en]])
    data.table(評価点 = en, key_ = j, 形 = NMS[[j]], h = h,
               est = z[["est"]], se = z[["se"]])
  }))))))
cur[, `:=`(t = fifelse(se > 0, est / se, NA_real_),
           lo = est - CRIT * se, hi = est + CRIT * se)]
sv(cur, "t30_curve")

hr("2. 曲線（標本平均の評価点、%＝対数収量の変化）")
show_h <- c(1, 3, 6, 11, 15, 20)
pv <- dcast(cur[評価点 == "標本平均" & h %in% show_h],
            形 + key_ ~ h, value.var = "est")
setcolorder(pv, c("key_", "形"))
print(pv[match(names(NMS), key_), c("形", as.character(show_h)), with = FALSE][
  , lapply(.SD, function(x) if (is.numeric(x)) sprintf("%+.3f%%", 100 * x) else x)],
  row.names = FALSE)
# 4形の幅は**スクリプトが出す**。手計算して doc に書くと落ちる（T28 所見3）。
# **monotone ではない** —— 4形は h ~ 7 付近で交差するので、幅はそこで一度縮む。
wid <- cur[評価点 == "標本平均" & h %in% show_h,
           .(幅 = max(est) - min(est), 最大 = 形[which.max(est)],
             最小 = 形[which.min(est)]), by = h][order(h)]
cat("\n4形の幅（%pt）\n")
print(wid[, .(h, 幅 = sprintf("%.3f", 100 * 幅), 最も軽い = 最大, 最も重い = 最小)],
      row.names = FALSE)
# **谷は show_h の6点ではなくグリッド全体で探す。** show_h 上の最小（h=6 の 0.382）は
# 本当の谷ではない —— 真の谷は h=7.25 の 0.037 %pt で、**桁がひとつ違う**。
# `wid[which.min(..[h>1]) + 1]` のような部分集合インデックス＋定数補正も使わない
# （show_h に 1 以下の点を足した瞬間に黙って1行ずれる）。
wtr <- cur[評価点 == "標本平均" & h > 1, .(幅 = max(est) - min(est)), by = h
           ][order(幅)][1]
cat(sprintf("→ 幅は単調ではない：**h=%g で %.3f %%pt まで縮み**（4形がここで交差する）、h=%g で %.3f %%pt まで開く\n",
            wtr$h, 100 * wtr$幅, wid[.N, h], 100 * wid[.N, 幅]))
cat(sprintf("  （show_h の6点だけで探すと谷は h=%g の %.3f %%pt に見えるが、これは本当の谷ではない）\n",
            wid[h > 1][which.min(幅), h], 100 * wid[h > 1][, min(幅)]))

# **どこで有意か**も手で読まない。|t| >= 1.96 となる h の集合を**下端と上端の両方**で出す。
# 最大だけを「N 日まで」と書くと h=1 から続く区間に読めてしまうが、**ビンとスプラインは
# h <= 5 で有意な点が1つも無い**（どちらも下端が 5.25 日）。
sigset <- cur[評価点 == "標本平均" & h >= 1 & abs(t) >= CRIT,
              .(下端 = min(h), 上端 = max(h), 点数 = .N), by = .(key_, 形)]
sigset <- merge(data.table(key_ = names(NMS), 形 = unname(NMS)), sigset,
                by = c("key_", "形"), all.x = TRUE)
sigset[, 判定 := fifelse(is.na(下端), "h>=1 で有意な点なし",
                sprintf("[%g, %g] 日%s", 下端, 上端,
                        fifelse(上端 >= HMAX, "（上端は描画範囲の端）", "")))]
cat("\n5%有意となる h の範囲（|t| >= 1.96。グリッドは 0.25 刻み。**最大だけを書かない**）\n")
print(sigset[match(names(NMS), key_), .(形, 有意な範囲 = 判定)], row.names = FALSE)

# |t| のピーク位置も手で読まない（初稿はスプラインの最強点を h=13 と書いたが 12.25 だった）
pkt <- cur[評価点 == "標本平均" & h >= 1][, .SD[which.max(abs(t))], by = .(key_, 形)]
cat("\n|t| が最大になる h\n")
pkt[, 備考 := fifelse(key_ == "pool", "**t は h に依らず一定なのでピークは任意の点**",
            fifelse(key_ == "bin", "最上位ビン内なので 11 日以上どこでも同じ", ""))]
print(pkt[match(names(NMS), key_),
          .(形, h, 推定 = sprintf("%+.3f%%", 100 * est), t = round(t, 2), 備考)],
      row.names = FALSE)

cat("\n（95% CI。se は各スペック自身の市町村クラスター VCV から）\n")
ci <- cur[評価点 == "標本平均" & h %in% c(3, 11, 20)]
ci[, key_ := factor(key_, levels = names(NMS))]
print(ci[order(key_, h), .(形, h, 推定 = sprintf("%+.3f%%", 100 * est),
                           CI = sprintf("[%+.3f, %+.3f]", 100 * lo, 100 * hi),
                           t = round(t, 2))], row.names = FALSE)

# ----- 区間別の勾配（スプライン・ビンの読み替え用） --------------------------
seg <- c(0, KNOT, Inf)
segt <- rbindlist(lapply(seq_len(length(seg) - 1), function(m) {
  i <- s$h >= seg[m] & s$h < seg[m + 1]
  data.table(区間 = sprintf("[%g, %s)", seg[m],
                            if (is.infinite(seg[m+1])) "Inf" else seg[m+1]),
             n = sum(i), 標本比 = mean(i), 平均h = mean(s$h[i]))
}))
sv(segt, "t30_segments")

# =============================================================================
# 4. 検算（4本すべて既存の出力との突き合わせ。ずれていれば落ちる）
# =============================================================================
hr("3. 検算")
chk <- list()

# 検算1：m(0) = 0 が4形すべてで厳密に成り立つか（曲線を重ねる前提そのもの）
z0 <- sapply(names(RSET), function(j) mh(j, 0, EV$`標本平均`)[["est"]])
chk[[1]] <- data.table(検算 = "1 m(0)=0（4形）", 対象 = paste(names(z0), collapse = "/"),
                       値 = max(abs(z0)), 基準 = 0, 誤差 = max(abs(z0)))
cat(sprintf("検算1  m(0) の最大絶対値 = %.1e（4形すべて。基底に定数項が無いことの確認）\n",
            max(abs(z0))))
stopifnot(max(abs(z0)) < 1e-12)

# 検算2：スプラインの区間勾配が t27_gradients.csv の「標本平均」列を再現するか
gr <- fread(file.path(OUT, "t27_gradients.csv"), encoding = "UTF-8")
mid <- c(1.5, 4.5, 8.5, 15)   # 各区間の内点
g_mine <- sapply(mid, function(h) {
  (mh("spl", h + 0.5, EV$`標本平均`)[["est"]] - mh("spl", h - 0.5, EV$`標本平均`)[["est"]])
})
g_ref <- gr[["dm/dh (標本平均)"]]
stopifnot(length(g_ref) == 4)
chk[[2]] <- data.table(検算 = "2 スプライン区間勾配", 対象 = gr$区間,
                       値 = g_mine, 基準 = g_ref, 誤差 = abs(g_mine - g_ref))
print(chk[[2]][, .(区間 = 対象, 本図 = round(値, 8), t27 = round(基準, 8),
                   誤差 = formatC(誤差, format = "e", digits = 1))], row.names = FALSE)
stopifnot(max(abs(g_mine - g_ref)) < 1e-9)

# 検算3：ビンの主効果が t23_bin_coefs.csv を再現するか
bc <- fread(file.path(OUT, "t23_bin_coefs.csv"), encoding = "UTF-8")
b_mine <- unname(coef(MOD$bin)[paste0("B_", bc$bin)])
chk[[3]] <- data.table(検算 = "3 ビン主効果", 対象 = bc$bin,
                       値 = b_mine, 基準 = bc$主効果, 誤差 = abs(b_mine - bc$主効果))
print(chk[[3]][, .(ビン = 対象, 本図 = round(値, 8), t23 = round(基準, 8),
                   誤差 = formatC(誤差, format = "e", digits = 1))], row.names = FALSE)
stopifnot(max(chk[[3]]$誤差) < 1e-9)

# 検算4：二次と線形プールの交差項が t22_curvature.csv を再現するか
cv <- fread(file.path(OUT, "t22_curvature.csv"), encoding = "UTF-8")[var == HEAT]
ref4 <- c(lin_D = cv$lin_D, qua_D = cv$qua_D, qua_D2 = cv$qua_D2, qua_G2 = cv$qua_G2)
mine4 <- c(lin_D = unname(coef(MOD$pool)["D"]), qua_D = unname(coef(MOD$quad)["D"]),
           qua_D2 = unname(coef(MOD$quad)["D2"]), qua_G2 = unname(coef(MOD$quad)["G2"]))
chk[[4]] <- data.table(検算 = "4 二次・プールの係数", 対象 = names(ref4),
                       値 = unname(mine4), 基準 = unname(ref4),
                       誤差 = abs(mine4 - ref4))
print(chk[[4]][, .(係数 = 対象, 本図 = round(値, 8), t22 = round(基準, 8),
                   誤差 = formatC(誤差, format = "e", digits = 1))], row.names = FALSE)
stopifnot(max(chk[[4]]$誤差) < 1e-9)

# 検算5（独立経路）：線形プールの m(Δ) - m(0) は T23/T27 の θ^pool_{Q_hist}(Δ) と
# **同一量**である。プール式は h について線形なので m(h+Δ) - m(h) = Δ·L が h を含まず、
# Q_hist は全標本＝修飾変数の標本平均だから、荷重が一致する（T23 §0 の代数）。
# **他の3形では一致しない**（θ は h の分布上の平均で、m(Δ) - m(0) ではない）ので、
# この検算はプール行だけに当てる。se まで合わないと落ちる。
th <- fread(file.path(OUT, "t27_theta.csv"), encoding = "UTF-8")
ref5 <- th[Q == "Q_hist" & key_ == "pool"][order(Delta)]
m5 <- rbindlist(lapply(ref5$Delta, function(D) {
  z <- mh("pool", D, EV$`標本平均`); data.table(Delta = D, est = z[["est"]], se = z[["se"]]) }))
chk[[5]] <- data.table(検算 = "5 独立経路 θ^pool_Qhist", 対象 = paste0("Δ=", ref5$Delta),
                       値 = m5$est, 基準 = ref5$theta, 誤差 = abs(m5$est - ref5$theta))
chk[[6]] <- data.table(検算 = "5 独立経路 se", 対象 = paste0("Δ=", ref5$Delta),
                       値 = m5$se, 基準 = ref5$se, 誤差 = abs(m5$se - ref5$se))
print(data.table(Δ = ref5$Delta, 本図 = round(m5$est, 8), t27 = round(ref5$theta, 8),
                 誤差_θ = formatC(abs(m5$est - ref5$theta), format = "e", digits = 1),
                 誤差_se = formatC(abs(m5$se - ref5$se), format = "e", digits = 1)),
      row.names = FALSE)
stopifnot(max(abs(m5$est - ref5$theta)) < 1e-12, max(abs(m5$se - ref5$se)) < 1e-12)

chkd <- rbindlist(chk)
sv(chkd, "t30_checks")
cat(sprintf("\n検算5本すべて通過（最大誤差 %.1e）。**これらは既存出力との突き合わせなので、\n",
            max(chkd$誤差)))
cat("  スペックの作りが T22/T23/T27 からずれれば落ちる。**\n")

# =============================================================================
# 5. 曝露の分布（図の下段。どこに標本があるか）
# =============================================================================
sup <- s[, .(n = .N), by = .(hi_ = pmin(floor(h), HMAX))][order(hi_)]
sup[, 標本比 := n / N]
setnames(sup, "hi_", "h")
sv(sup, "t30_support")

# =============================================================================
# 6. 作図
# -----------------------------------------------------------------------------
# 配色は t22_figs.R / t29_figs_scenario.R と同一（図の集合として1つの系統に見せる）。
# **線種と直接ラベルを必ず付ける** —— 赤(ビン)と緑(スプライン)の CVD 分離は
# ΔE 7.3（protan）で 8 を下回るので、色だけに同定を載せてはいけない。
# =============================================================================
BLUE <- "#2a78d6"; RED <- "#e34948"; GREEN <- "#2e8b57"
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRID <- "#e1e0d9"; BASE <- "#c3c2b7"; SURF <- "#ffffff"
FONT <- "Yu Gothic"

SCOL <- setNames(c(INK, BLUE, RED, GREEN), NMS)
# **赤(ビン)と緑(スプライン)は色だけでは分離しない**（protan の ΔE 7.3 < 8）。
# 二次符号を2つ載せる：**線種**と**右端の直接ラベル**。初稿は SLTY が3形とも solid で、
# しかもビンは geom_step が linetype を一切受け取っていなかった（コメントだけが
# 「線種で分けている」と言っていた）。ここで実際に分ける。
SLTY <- setNames(c("longdash", "solid", "solid", "twodash"), NMS)

thm <- theme_minimal(base_family = FONT, base_size = 19) +
  theme(
    plot.background  = element_rect(fill = SURF, colour = NA),
    panel.background = element_rect(fill = SURF, colour = NA),
    panel.grid.major.y = element_line(colour = GRID, linewidth = 0.35),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line.x  = element_line(colour = BASE, linewidth = 0.5),
    axis.ticks   = element_blank(),
    axis.text    = element_text(colour = INK2, size = 18),
    axis.title.x = element_text(colour = MUTED, size = 17),
    # y 軸タイトルが目盛ラベルに重なるので右マージンを明示的に空ける
    axis.title.y = element_text(colour = MUTED, size = 17, margin = margin(r = 10)),
    plot.title    = element_text(colour = INK,  size = 24, face = "bold", hjust = 0),
    plot.subtitle = element_text(colour = INK2, size = 18, hjust = 0),
    legend.position = "none",
    plot.margin   = margin(10, 16, 4, 10)
  )

pc <- function(x) 100 * x
cu <- cur[評価点 == "標本平均"]
cu[, 形 := factor(形, levels = NMS)]
# ビンは階段。他は折れ線/曲線
stepd <- cu[key_ == "bin"]
lined <- cu[key_ != "bin"]
# CI は節点と外挿点だけに置く（全点に誤差棒を置かない）
# CI を置く h。**本図の見出しの主張（§0.3）は h=20 にある** —— h=15 では4形とも CI が
# ゼロを外すので、15 を描いて 20 を描かないと図が主張の逆を示す。上の CI 表と同じ
# 3/11/20 に揃える（初稿は 3/11/15 で、表と図が食い違っていた）。
EB <- c(3, 11, 20)
ebd <- cu[h %in% EB]
ebd[, hx := h + 0.34 * (as.integer(形) - 2.5)]   # 形ごとに微小 dodge
# 直接ラベル（色だけに同定を載せない。凡例は出さない）。
# 右端で4本が 0.23 %pt 以内に寄るので、**縦に最小間隔を強制して重なりを潰す**。
lab <- cu[h == HMAX, .(形, key_, h = HMAX, y0 = pc(est))][order(y0)]
lab[, y := y0]
GAPMIN <- 0.30
for (i in 2:nrow(lab)) if (lab$y[i] - lab$y[i - 1] < GAPMIN)
  lab$y[i] <- lab$y[i - 1] + GAPMIN

yr <- range(c(pc(cu$est), pc(ebd$lo), pc(ebd$hi)))
yr <- yr + c(-0.25, 0.25)

pA <- ggplot() +
  annotate("rect", xmin = HP95, xmax = HMAX + 1.6, ymin = yr[1], ymax = yr[2],
           fill = GRID, alpha = 0.45) +
  annotate("text", x = HP95 + 0.3, y = yr[2] - 0.12,
           label = sprintf("この帯より右は標本の %.1f%% しかない", 100 * mean(s$h > HP95)),
           hjust = 0, family = FONT, size = 5.4, colour = MUTED) +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.5) +
  geom_vline(xintercept = KNOT, colour = GRID, linewidth = 0.35, linetype = "dotted") +
  geom_errorbar(data = ebd, aes(x = hx, ymin = pc(lo), ymax = pc(hi), colour = 形),
                width = 0, linewidth = 0.85, alpha = 0.75) +
  geom_step(data = stepd, aes(x = h, y = pc(est), colour = 形, linetype = 形),
            linewidth = 1.5, direction = "hv") +
  geom_line(data = lined, aes(x = h, y = pc(est), colour = 形, linetype = 形),
            linewidth = 1.5) +
  geom_segment(data = lab, aes(x = h + 0.75, xend = h + 1.15, y = y0, yend = y, colour = 形),
               linewidth = 0.5, alpha = 0.6) +
  geom_text(data = lab, aes(x = h + 1.32, y = y, label = 形, colour = 形),
            hjust = 0, family = FONT, size = 6.0, fontface = "bold") +
  scale_colour_manual(values = SCOL) +
  scale_linetype_manual(values = SLTY) +
  scale_x_continuous(breaks = c(0, KNOT, 15, HMAX), limits = XLIM, expand = c(0, 0)) +
  scale_y_continuous(labels = function(x) sprintf("%+.0f%%", x)) +
  coord_cartesian(ylim = yr) +
  labs(title = "同じ標本・同じ評価点でも、関数形で被害の出方が食い違う",
       subtitle = "m(h) − m(0)：HD35 が 0 日から h 日になったときの予測変化。修飾変数は標本平均、縦棒は 95% CI",
       x = NULL, y = "予測収量変化（%）") +
  thm

# **棒は x = h に中心を置く**（上段の曲線と同じ x 規約。初稿は h + 0.5 で、
# 37.1% の h=0 の棒が m(0) ではなく 0→1 区間の下に座っていた）。
pB <- ggplot(sup, aes(x = h, y = 100 * 標本比)) +
  geom_col(fill = BASE, width = 0.9) +
  geom_col(data = sup[h == 0], fill = MUTED, width = 0.9) +
  annotate("text", x = 0.7, y = 100 * sup[h == 0, 標本比] - 3.5,
           label = sprintf("h = 0 が %.1f%%", 100 * sup[h == 0, 標本比]),
           hjust = 0, family = FONT, size = 5.4, colour = INK2) +
  # 最上段の棒は h >= HMAX をまとめた分（pmin）なので、目盛も "20+" と書く
  scale_x_continuous(breaks = c(0, KNOT, 15, HMAX), limits = XLIM,
                     labels = c("0", as.character(KNOT), "15", paste0(HMAX, "+")),
                     expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0, 15, 30)) +
  labs(x = "登熟期の HD35（日最高気温 35℃以上の日数）", y = "標本比（%）") +
  thm + theme(plot.margin = margin(0, 16, 8, 10))

p <- plot_grid(pA, pB, ncol = 1, align = "v", axis = "lr",
               rel_heights = c(1, 0.30))
PNG <- file.path(FIGS, "fig_t30_funcform.png")
ggsave(PNG, p, width = 12.6, height = 8.2, dpi = 200, bg = SURF)
cat(sprintf("\n  -> %s\n", PNG))

hr("4. 図から読めること（数値は上の表が正本）")
# **初稿はここで h=3/11/20 の3点だけから「食い違いは高用量側に集中する」と印字していた。
# それはこのタスク自身が §6.1 で撤回し §5-6 で禁止した、まさにその引き方である。**
# 谷を含めて書くか、書かない。
cat(sprintf("・4形の幅が最大になるのは h = %g 日の %.3f %%pt（最も重い %s、最も軽い %s）\n",
            wid[.N, h], 100 * wid[.N, 幅], wid[.N, 最小], wid[.N, 最大]))
cat(sprintf("・**ただし単調ではない。** h = %g 日で %.3f %%pt まで縮む（4形がここで交差する）ので、\n",
            wtr$h, 100 * wtr$幅))
cat("  「h とともに単調に開く」とは書けない。書けるのは「最大になるのは高用量側」まで\n")
sg20 <- sigset[!is.na(上端) & 上端 >= HMAX, 形]
cat(sprintf("・h = %g 日で5%%有意を保つのは %s —— **どちらも定式化が高用量の変化を封じている形**\n",
            HMAX, paste(sg20, collapse = " と ")))
cat(sprintf("  （プールは t = %.2f が h に依らず一定、ビンは h >= 11 で点推定も se も動かない）\n",
            cu[key_ == "pool" & h == HMAX, t]))
cat(sprintf("・h = 3 日では、低用量区間に自分の係数を持つ2形が被害を検出しない：ビン %+.3f%% (t %.2f)、\n",
            100 * cu[key_ == "bin" & h == 3, est], cu[key_ == "bin" & h == 3, t]))
cat(sprintf("  スプライン %+.3f%% (t %.2f)。大域的な形を課す2形は検出する：プール %+.3f%% (t %.2f)、\n",
            100 * cu[key_ == "spl" & h == 3, est], cu[key_ == "spl" & h == 3, t],
            100 * cu[key_ == "pool" & h == 3, est], cu[key_ == "pool" & h == 3, t]))
cat(sprintf("  二次 %+.3f%% (t %.2f)。**割れ目は「報告式 対 それ以外」ではない**\n",
            100 * cu[key_ == "quad" & h == 3, est], cu[key_ == "quad" & h == 3, t]))
cat("\n完了。\n")
