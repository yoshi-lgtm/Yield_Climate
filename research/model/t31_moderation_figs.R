# =============================================================================
# T31: 整備率による被害関数の違いと、交差偏微分の符号反転
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t31_moderation_figs.R
#
# 入力 : research/model/kanto_panel_2000_2023.csv
#        results/city_coastdist.csv / city_forest.csv
#        research/model/output/{t22_curvature,t22_delta_profile,t23_bin_coefs,
#                               t27_gradients,t30_curve}.csv（検算用。**5本とも無いと落ちる**）
# 出力 : research/model/output/t31_{quartile,dmdc,d2mdhdc,cross,checks}.csv
#        research/slides/figs/fig_t31_quartile.png
#        research/slides/figs/fig_t31_crosspartial.png
#
# -----------------------------------------------------------------------------
# 何のための図か（T30 の続き。推定は何も新しくしない）
# -----------------------------------------------------------------------------
# T30 は修飾変数を標本平均に固定して m(h) を4形並べた。本タスクは**整備率 c の方向**に
# 開く。RQ2（農地基盤・地理的属性によって高温感応度はどう異なるか）の図である。
#
#   図1  m(h | c = c_q)  を整備率の四分位群平均ごとに。4形 × 4分位
#   図2  整備率の効き方そのものを2つの微分で。**この2つは別の量である**
#          (A)  d[m(h)-m(0)]/dc  整備率が**高温による損失**をどれだけ動かすか（用量 h で）
#               **これは d(logY)/dc ではない。** 年 × 整備率の水準項 Lconsol30_<year>
#               （-0.0169 [2015] 〜 +0.0477 [2010]、平均絶対値 0.0123）は m(h)-m(0)
#               の差で消えるので、この図には入っていない。h=0 でゼロなのは
#               「整備率を上げても収量が動かない」ではなく、**差の基準点**だからである
#          (B)  d2m/dh dc (h)    高温の限界被害が整備率でどれだけ緩和されるか = delta(h)
#
# -----------------------------------------------------------------------------
# 「符号反転」は2つある。混ぜてはいけない
# -----------------------------------------------------------------------------
# `261109_dose_dependence_T22.md` §4.2 の **h* = 5.62 日は (B) の反転点**である
# （delta(h) = -0.00273 + 0.000486h の零点）。**(A) の反転点はそれとは別**で、
# 二次では -D/D2 = 11.2 日になる。本スクリプトは両方を出して**位置と意味を分けて書く**。
#
# あわせて、プロジェクト内に「ビンの delta」が**3つ**あることを数値で確認する
# （どれも間違いではない。**別の回帰の別の係数**である）。
#   (i)   omega 分解の delta_b     1[b]*h*c の係数。単位は 日*c あたり。t22_decomp_by_level
#   (ii)  用量反応ビンの Bc_b      1[b]*c   の係数。単位は c あたり。    t23_bin_coefs
#   (iii) (ii) の per_day          (ii) / 平均 h。単位は 日*c あたり。   t22_bin_profile
# **3つとも符号が正になるのは b11p だけ**で、反転の位置については一致する。
# 本図が描くのは (ii) である（用量反応スペックの dm/dc だから）。
#
# -----------------------------------------------------------------------------
# 評価点（T30 §0.5 と同じ規律）
# -----------------------------------------------------------------------------
# 図1 は c を四分位群平均で動かし、**coast・forest は標本平均に固定**する。
# 図2 は dm/dc・d2m/dh dc とも **c に依存しない**（モデルが c について線形なので）。
# coast・forest にも依存しない。したがって図2 に評価点の任意性は無い。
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
stopifnot(dir.exists(OUT)); dir.create(FIGS, showWarnings = FALSE, recursive = TRUE)

CTRL <- c("GSR_78", "APCP_78")
HEAT <- "obs_HD35"
BRK  <- c(-1, 0, 2, 5, 10, Inf)
BLAB <- c("b0", "b1_2", "b3_5", "b6_10", "b11p")
KNOT <- c(3, 6, 11)
HMAX <- 20
HP95 <- 13
CRIT <- 1.96
# **HMAX・HP95 は固定値なので、データが入れ替わると黙って嘘になる**（T30 所見8）。
# ガードは標本を作ったあと（SHARE_ABOVE の定義の直前）に置く。
XLIM <- c(-0.6, HMAX + 7.2)

sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }
hr <- function(t) cat("\n", strrep("=", 78), "\n", t, "\n", strrep("=", 78), "\n", sep = "")

# =============================================================================
# 1. 標本・スペック（T27・T30 と同一）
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

# ----- HMAX・HP95 をデータに当てる（T30 所見8。T31 初稿では落ちていた）------
q95 <- unname(quantile(s$h, 0.95)); cov_ <- mean(s$h <= HMAX)
SHARE_ABOVE <- 100 * mean(s$h > HP95)      # 図の副題はこの値を使う（直書きしない）
if (abs(q95 - HP95) > 1)
  stop(sprintf("HP95 = %g が標本の95分位 %g からずれた（パネルが更新された？）", HP95, q95))
if (cov_ < 0.98)
  stop(sprintf("HMAX = %g の被覆が %.3f に落ちた（描画範囲を見直すこと）", HMAX, cov_))
cat(sprintf("標本 %d行 / %d市町村 / %d年。95分位 %g 日、h<=%g の被覆 %.1f%%、h>%g は %.1f%%\n",
            N, G, K, q95, HMAX, 100 * cov_, HP95, SHARE_ABOVE))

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

ffe <- function(r) as.formula(sprintf("log_yield ~ %s | city_id + year",
                                      paste(r, collapse = " + ")))
binnm <- function(tag) paste0("B", tag, "_", BNZ)
splnm <- function(tag) paste0(tag, SPL)
RSET <- list(
  pool = c("h", "D", "G", "F_", lv, CTRL),
  quad = c("h", "h2", "D", "D2", "G", "G2", "F_", "F2", lv, CTRL),
  bin  = c(binnm(""), binnm("c"), binnm("k"), binnm("f"), lv, CTRL),
  spl  = c(SPL, splnm("c"), splnm("k"), splnm("f"), lv, CTRL))
NMS <- c(pool = "線形プール（報告式）", quad = "二次",
         bin = "用量ビン", spl = "スプライン")
MOD <- lapply(RSET, function(r) feols(ffe(r), s, cluster = ~city_id,
                                      fixef.rm = "none", ssc = ssc(K.fixef = "full"),
                                      warn = FALSE, notes = FALSE))
VC <- lapply(names(RSET), function(j) vcov(MOD[[j]], cluster = ~city_id))
names(VC) <- names(RSET)
for (j in names(RSET)) stopifnot(identical(names(coef(MOD[[j]])), RSET[[j]]))

KBAR <- mean(s$coast); FBAR <- mean(s$forest); CBAR <- mean(s$consol30)

# =============================================================================
# 2. 荷重ベクトル：m(h|c)、dm/dc(h)、d2m/dh dc(h)
# -----------------------------------------------------------------------------
# どれも係数の固定重み線形結合なので、点推定・se が各スペック自身の VCV から出る。
# **(B) は c にも coast/forest にも依存しない**（モデルが修飾について線形だから）。
# =============================================================================
basis <- function(h) list(sp = c(h, pmax(h - KNOT, 0)),          # スプライン基底
                          bb = as.character(cut(h, breaks = BRK, labels = BLAB)))
dbasis <- function(h) c(1, as.numeric(h > KNOT))                 # その h 微分

zero_a <- function(j) setNames(numeric(length(RSET[[j]])), RSET[[j]])

# (0) m(h|c) - m(0|c)
a_m <- function(j, h, cc) {
  a <- zero_a(j); bs <- basis(h)
  if (j == "pool") a[c("h", "D", "G", "F_")] <- h * c(1, cc, KBAR, FBAR)
  else if (j == "quad") {
    a[c("h", "D", "G", "F_")]    <- h   * c(1, cc, KBAR, FBAR)
    a[c("h2", "D2", "G2", "F2")] <- h^2 * c(1, cc, KBAR, FBAR)
  } else if (j == "bin") {
    if (bs$bb != "b0") a[paste0(c("B_", "Bc_", "Bk_", "Bf_"), bs$bb)] <-
      c(1, cc, KBAR, FBAR)
  } else for (m in seq_along(SPL))
    a[paste0(c("", "c", "k", "f"), SPL[m])] <- bs$sp[m] * c(1, cc, KBAR, FBAR)
  a
}
# (A) dm/dc (h)
a_dc <- function(j, h) {
  a <- zero_a(j); bs <- basis(h)
  if (j == "pool") a["D"] <- h
  else if (j == "quad") { a["D"] <- h; a["D2"] <- h^2 }
  else if (j == "bin") { if (bs$bb != "b0") a[paste0("Bc_", bs$bb)] <- 1 }
  else for (m in seq_along(SPL)) a[paste0("c", SPL[m])] <- bs$sp[m]
  a
}
# (B) d2m/dh dc (h) = delta(h)。**ビンは定義されない**（階段の微分は節点の点質量）
a_d2 <- function(j, h) {
  a <- zero_a(j); db <- dbasis(h)
  if (j == "pool") a["D"] <- 1
  else if (j == "quad") { a["D"] <- 1; a["D2"] <- 2 * h }
  else if (j == "spl") for (m in seq_along(SPL)) a[paste0("c", SPL[m])] <- db[m]
  else return(NULL)
  a
}
ev <- function(j, a) { if (is.null(a)) return(c(est = NA, se = NA))
  c(est = sum(a * coef(MOD[[j]])), se = sqrt(max(drop(t(a) %*% VC[[j]] %*% a), 0))) }

# KNOT - 1e-9 を入れないと geom_step が節点の**次のグリッド点**で飛んで描かれ、
# 図が t31_cross.csv の「節点 3 で飛ぶ」と食い違う（T30 と同じ手当て）。
HGRID <- sort(unique(c(seq(0, HMAX, by = 0.25), KNOT, KNOT - 1e-9, 1, 2, 5, 10, HP95)))
HGRID <- HGRID[HGRID >= 0 & HGRID <= HMAX]

# =============================================================================
# 3. 図1 のデータ：整備率の四分位群ごとの被害関数
# -----------------------------------------------------------------------------
# `consol30` は時間不変なので、行レベルの四分位は「パネル長で重みづけた市町村の
# 四分位」である（T30 の評価点が行レベルの平均なのに合わせる）。
# =============================================================================
qcut <- quantile(s$consol30, c(0, .25, .5, .75, 1), names = FALSE)
s[, cq := cut(consol30, breaks = unique(qcut), include.lowest = TRUE, labels = FALSE)]
qsum <- s[, .(n = .N, 市町村数 = uniqueN(city_id), c平均 = mean(consol30),
              c最小 = min(consol30), c最大 = max(consol30)), by = cq][order(cq)]
# **2桁だと Q1 が「0.00」になって縮退して見える**（実際は平均 0.0021、範囲 [0, 0.021]）。
# 3桁にして、範囲も凡例に出す
qsum[, ラベル := sprintf("Q%d（整備率 %.3f）", cq, c平均)]
hr("1. 整備率の四分位")
print(qsum[, .(分位 = cq, n, 市町村数, c平均 = round(c平均, 4),
               範囲 = sprintf("[%.3f, %.3f]", c最小, c最大))], row.names = FALSE)
cat(sprintf("標本平均 %.4f（T30 の評価点）。IQR（P75 − P25）= %.4f\n",
            CBAR, qcut[4] - qcut[2]))
sv(qsum, "t31_quartile_def")

q1 <- rbindlist(lapply(seq_len(nrow(qsum)), function(qq) rbindlist(lapply(
  names(RSET), function(j) rbindlist(lapply(HGRID, function(h) {
    z <- ev(j, a_m(j, h, qsum$c平均[qq]))
    data.table(分位 = qsum$ラベル[qq], cq = qsum$cq[qq], key_ = j, 形 = NMS[[j]],
               h = h, est = z[["est"]], se = z[["se"]])
  }))))))
q1[, `:=`(lo = est - CRIT * se, hi = est + CRIT * se)]
sv(q1, "t31_quartile")

hr("2. 図1：h = 11 日での4分位の開き（%）")
pv1 <- dcast(q1[h == 11], 形 + key_ ~ cq, value.var = "est")
setnames(pv1, as.character(qsum$cq), paste0("Q", qsum$cq))
pv1[, `Q4-Q1` := get("Q4") - get("Q1")]
print(pv1[match(names(NMS), key_)][, c("形", paste0("Q", qsum$cq), "Q4-Q1"), with = FALSE][
  , lapply(.SD, function(x) if (is.numeric(x)) sprintf("%+.3f%%", 100 * x) else x)],
  row.names = FALSE)

# =============================================================================
# 4. 図2 のデータ：2つの微分と、その符号反転
# =============================================================================
mk <- function(f, lab) rbindlist(lapply(names(RSET), function(j)
  rbindlist(lapply(HGRID, function(h) {
    z <- ev(j, f(j, h))
    data.table(量 = lab, key_ = j, 形 = NMS[[j]], h = h,
               est = z[["est"]], se = z[["se"]]) }))))
dmdc <- mk(a_dc, "d[m(h)-m(0)]/dc")
d2   <- mk(a_d2, "d2m/dhdc")[!is.na(est)]
for (x in list(dmdc, d2)) x[, `:=`(t = fifelse(se > 0, est / se, NA_real_),
                                   lo = est - CRIT * se, hi = est + CRIT * se)]
sv(dmdc, "t31_dmdc"); sv(d2, "t31_d2mdhdc")

# ----- 符号反転点 -----------------------------------------------------------
# 二次は解析解がある。スプライン・ビンはグリッド／区間で探す。
Dq <- coef(MOD$quad)[["D"]]; D2q <- coef(MOD$quad)[["D2"]]
# **グリッドの「次の節点」を返してはいけない**（所見1）。dm/dc はスプラインでは
# 区分線形なので、挟んだ2点から**線形内挿で真の零点**が出る。0.25 刻みのグリッド節点を
# そのまま返すと最大 0.25 日ぶん上に偏り、それが図の注記と doc の区間に伝播する。
cross_lin <- function(dt, j) {
  z <- dt[key_ == j & h > 0][order(h)]
  i <- which(diff(sign(z$est)) != 0)
  if (!length(i)) return(NA_real_)
  i <- i[1]; x0 <- z$h[i]; x1 <- z$h[i + 1]; y0 <- z$est[i]; y1 <- z$est[i + 1]
  x0 + (x1 - x0) * y0 / (y0 - y1)
}
# 階段（区間定数）の量は「零点」を持たない。飛ぶ場所＝節点そのものを返す。
jump_knot <- function(dt, j) {
  z <- dt[key_ == j & h > 0][order(h)]
  i <- which(diff(sign(z$est)) != 0)
  if (!length(i)) return(NA_real_)
  k <- KNOT[which.min(abs(KNOT - z$h[i[1] + 1]))]
  stopifnot(abs(k - z$h[i[1] + 1]) <= 0.25)   # 節点以外で飛んだら設計の誤り
  k
}
crs <- rbindlist(list(
  data.table(量 = "d[m(h)-m(0)]/dc（高温被害への効き）", 形 = NMS[["pool"]],
             反転h = NA_real_, 根拠 = sprintf("delta_hat = %+.5f なので h>0 で常に%s",
               coef(MOD$pool)[["D"]], if (coef(MOD$pool)[["D"]] > 0) "正" else "負")),
  data.table(量 = "d[m(h)-m(0)]/dc（高温被害への効き）", 形 = NMS[["quad"]],
             反転h = -Dq / D2q, 根拠 = "解析解 -D/D2"),
  data.table(量 = "d[m(h)-m(0)]/dc（高温被害への効き）", 形 = NMS[["bin"]],
             反転h = NA_real_, 根拠 = { bp <- coef(MOD$bin)[paste0("Bc_", BNZ)]
               i1 <- which(bp > 0)[1]      # BNZ[i] の区間は (BRK[i+1], BRK[i+2]]
               sprintf("階段。正になるのは %s（下端 h > %g の境界）",
                       paste(BNZ[bp > 0], collapse = "・"), BRK[i1 + 1]) }),
  data.table(量 = "d[m(h)-m(0)]/dc（高温被害への効き）", 形 = NMS[["spl"]],
             反転h = cross_lin(dmdc, "spl"), 根拠 = "区分線形なので挟んだ2点から線形内挿"),
  data.table(量 = "d2m/dhdc = delta(h)", 形 = NMS[["pool"]],
             反転h = NA_real_, 根拠 = "定数。反転しない"),
  data.table(量 = "d2m/dhdc = delta(h)", 形 = NMS[["quad"]],
             反転h = -Dq / (2 * D2q), 根拠 = "解析解 -D/(2*D2) = T22 の h*"),
  data.table(量 = "d2m/dhdc = delta(h)", 形 = NMS[["spl"]],
             反転h = jump_knot(d2, "spl"), 根拠 = "区間定数。節点で不連続に飛ぶ（零点ではない）")))
sv(crs, "t31_cross")

hr("3. 符号反転点：**2つの量は別の場所で反転する**")
print(crs[, .(量, 形, 反転h = ifelse(is.na(反転h), "—", sprintf("%.2f 日", 反転h)), 根拠)],
      row.names = FALSE)

cat("\nビンの dm/dc（= Bc_b。用量反応スペックの整備率交差）\n")
bq <- data.table(ビン = BNZ, 係数 = unname(coef(MOD$bin)[paste0("Bc_", BNZ)]),
                 t = unname(coef(MOD$bin)[paste0("Bc_", BNZ)] /
                            se(MOD$bin)[paste0("Bc_", BNZ)]))
print(bq[, .(ビン, 係数 = round(係数, 6), t = round(t, 2),
             符号 = fifelse(係数 > 0, "＋（整備が助ける）", "−（整備が足を引っぱる）"))],
      row.names = FALSE)

cat("\nスプラインの d2m/dhdc（区間定数）\n")
segd <- rbindlist(lapply(seq_along(SPL), function(m) {
  lo_ <- c(0, KNOT)[m]; hi_ <- c(KNOT, Inf)[m]
  z <- ev("spl", a_d2("spl", (lo_ + min(hi_, HMAX)) / 2))
  data.table(区間 = sprintf("[%g, %s)", lo_, if (is.infinite(hi_)) "Inf" else hi_),
             delta = z[["est"]], se = z[["se"]], t = z[["est"]] / z[["se"]]) }))
print(segd[, .(区間, delta = round(delta, 6), t = round(t, 2),
               符号 = fifelse(delta > 0, "＋", "−"))], row.names = FALSE)

# =============================================================================
# 5. 検算（6本。すべて既存出力との突き合わせ）
# =============================================================================
hr("4. 検算")
chk <- list()

# 検算1：dm/dc(0) = 0 が4形すべてで厳密
z0 <- sapply(names(RSET), function(j) ev(j, a_dc(j, 0))[["est"]])
chk[[1]] <- data.table(検算 = "1 dm/dc(0)=0（基底構成。推定値に依存しない）", 対象 = names(z0),
                       値 = unname(z0), 基準 = 0, 誤差 = abs(unname(z0)))
# **これは既存出力との突き合わせではない。** a_dc(j,0) は4形とも恒等的にゼロ
# ベクトルなので、係数が何であっても 0 になる。落ちるのは**基底の作りが壊れたとき**
# だけ（例：BRK の下端を 0 にすると h=0 が b0 でなくなり、ここで落ちる）。
cat(sprintf("検算1  dm/dc(0) の最大絶対値 = %.1e（基底構成の検査。推定値には依存しない）\n",
            max(abs(z0))))
stopifnot(max(abs(z0)) < 1e-12)

# 検算2：二次の delta(h) が t22_delta_profile.csv を再現（9点すべて）
dp <- fread(file.path(OUT, "t22_delta_profile.csv"), encoding = "UTF-8")[var == HEAT]
m2 <- sapply(dp$h, function(h) ev("quad", a_d2("quad", h))[["est"]])
s2 <- sapply(dp$h, function(h) ev("quad", a_d2("quad", h))[["se"]])
chk[[2]] <- data.table(検算 = "2 二次の delta(h) = t22", 対象 = sprintf("h=%g", dp$h),
                       値 = m2, 基準 = dp$delta, 誤差 = abs(m2 - dp$delta))
cat(sprintf("検算2  t22_delta_profile の %d 点を再現。誤差 <= %.1e（se も <= %.1e）\n",
            nrow(dp), max(abs(m2 - dp$delta)), max(abs(s2 - dp$se))))
stopifnot(max(abs(m2 - dp$delta)) < 1e-12, max(abs(s2 - dp$se)) < 1e-12)

# 検算3：h* が t22_curvature.csv の h_star を再現
cv <- fread(file.path(OUT, "t22_curvature.csv"), encoding = "UTF-8")[var == HEAT]
hs <- -Dq / (2 * D2q)
chk[[3]] <- data.table(検算 = "3 h* = t22_curvature", 対象 = "h_star",
                       値 = hs, 基準 = cv$h_star, 誤差 = abs(hs - cv$h_star))
cat(sprintf("検算3  h* = %.6f（t22 は %.6f、誤差 %.1e）\n", hs, cv$h_star,
            abs(hs - cv$h_star)))
stopifnot(abs(hs - cv$h_star) < 1e-9)

# 検算4：スプラインの区間 delta が t27_gradients.csv の「d2m/dh dc」を再現
gr <- fread(file.path(OUT, "t27_gradients.csv"), encoding = "UTF-8")
chk[[4]] <- data.table(検算 = "4 スプライン delta = t27", 対象 = gr$区間,
                       値 = segd$delta, 基準 = gr[["d2m/dh dc"]],
                       誤差 = abs(segd$delta - gr[["d2m/dh dc"]]))
print(chk[[4]][, .(区間 = 対象, 本図 = round(値, 8), t27 = round(基準, 8),
                   誤差 = formatC(誤差, format = "e", digits = 1))], row.names = FALSE)
stopifnot(max(chk[[4]]$誤差) < 1e-9)

# 検算5：ビンの dm/dc が t23_bin_coefs.csv の整備率交差を再現
bc <- fread(file.path(OUT, "t23_bin_coefs.csv"), encoding = "UTF-8")
chk[[5]] <- data.table(検算 = "5 ビン dm/dc = t23", 対象 = bc$bin,
                       値 = bq$係数, 基準 = bc$整備率交差,
                       誤差 = abs(bq$係数 - bc$整備率交差))
print(chk[[5]][, .(ビン = 対象, 本図 = round(値, 8), t23 = round(基準, 8),
                   誤差 = formatC(誤差, format = "e", digits = 1))], row.names = FALSE)
stopifnot(max(chk[[5]]$誤差) < 1e-9)

# 検算6（接続）：c = 標本平均の曲線が T30 の t30_curve.csv を再現する
t30 <- fread(file.path(OUT, "t30_curve.csv"), encoding = "UTF-8")[評価点 == "標本平均"]
hchk <- c(1, 3, 6, 11, 15, 20)
m6 <- rbindlist(lapply(names(RSET), function(j) rbindlist(lapply(hchk, function(h)
  data.table(key_ = j, h = h, 値 = ev(j, a_m(j, h, CBAR))[["est"]])))))
m6 <- merge(m6, t30[h %in% hchk, .(key_, h, 基準 = est)], by = c("key_", "h"))
chk[[6]] <- data.table(検算 = "6 接続 m(h|c̄) = T30", 対象 = sprintf("%s h=%g", m6$key_, m6$h),
                       値 = m6$値, 基準 = m6$基準, 誤差 = abs(m6$値 - m6$基準))
cat(sprintf("検算6  T30 の曲線 %d 点を再現。誤差 <= %.1e\n",
            nrow(m6), max(chk[[6]]$誤差)))
stopifnot(nrow(m6) == length(hchk) * length(RSET), max(chk[[6]]$誤差) < 1e-12)

chkd <- rbindlist(chk)
sv(chkd, "t31_checks")
cat(sprintf("\n検算6本すべて通過（最大誤差 %.1e）。**うち検算2-6 の5本が T22/T23/T27/T30 の\n",
            max(chkd$誤差)))
cat("  出力との突き合わせで、スペックの作りがずれれば落ちる。検算1 だけは推定値に依存しない\n")
cat("  基底構成の検査である（突き合わせではない）。**\n")

# =============================================================================
# 6. 作図
# =============================================================================
BLUE <- "#2a78d6"; RED <- "#e34948"; GREEN <- "#2e8b57"
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRID <- "#e1e0d9"; BASE <- "#c3c2b7"; SURF <- "#ffffff"
FONT <- "Yu Gothic"
SCOL <- setNames(c(INK, BLUE, RED, GREEN), NMS)
SLTY <- setNames(c("longdash", "solid", "solid", "twodash"), NMS)
# **整備率の四分位は順序のある量**なので、カテゴリ色ではなく**逐次ランプ**を使う。
# dataviz の既定 blue ramp の step 250/400/550/700。--ordinal で検証済み
# （単調 L・隣接 ΔL >= 0.06・明端 2.06:1・単一色相 7°）。
QCOL <- c("#84b9f3", "#338ced", "#1b64be", "#0e3d7e")

thm <- theme_minimal(base_family = FONT, base_size = 17) +
  theme(
    plot.background  = element_rect(fill = SURF, colour = NA),
    panel.background = element_rect(fill = SURF, colour = NA),
    panel.grid.major.y = element_line(colour = GRID, linewidth = 0.35),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line.x  = element_line(colour = BASE, linewidth = 0.5),
    axis.ticks   = element_blank(),
    axis.text    = element_text(colour = INK2, size = 16),
    axis.title.x = element_text(colour = MUTED, size = 15),
    axis.title.y = element_text(colour = MUTED, size = 15, margin = margin(r = 10)),
    plot.title    = element_text(colour = INK,  size = 22, face = "bold", hjust = 0),
    plot.subtitle = element_text(colour = INK2, size = 16, hjust = 0),
    strip.text    = element_text(colour = INK,  size = 17, face = "bold", hjust = 0),
    legend.position = "top", legend.title = element_blank(),
    legend.text   = element_text(colour = INK2, size = 16),
    plot.margin   = margin(10, 16, 6, 10))
pc <- function(x) 100 * x

# ----- 図1：四分位ごとの被害関数 --------------------------------------------
q1[, 形 := factor(形, levels = NMS)]
q1[, 分位 := factor(分位, levels = qsum$ラベル)]
p1 <- ggplot(q1, aes(x = h, y = pc(est), colour = 分位, group = 分位)) +
  annotate("rect", xmin = HP95, xmax = HMAX, ymin = -Inf, ymax = Inf,
           fill = GRID, alpha = 0.45) +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.5) +
  geom_vline(xintercept = KNOT, colour = GRID, linewidth = 0.3, linetype = "dotted") +
  geom_step(data = q1[key_ == "bin"], linewidth = 1.15, direction = "hv") +
  geom_line(data = q1[key_ != "bin"], linewidth = 1.15) +
  facet_wrap(~ 形, nrow = 2) +
  scale_colour_manual(values = QCOL) +
  # ファセットを横に並べると、隣のパネルの「20」と自分の「0」がくっついて
  # 「200」に読めるので、両端に余白を取る
  scale_x_continuous(breaks = c(0, KNOT, HP95, HMAX), limits = c(0, HMAX),
                     expand = expansion(mult = 0.055)) +
  scale_y_continuous(labels = function(x) sprintf("%+.0f%%", x)) +
  labs(title = "整備率が高いほど被害が軽い、とは限らない —— 低用量域では逆である",
       subtitle = sprintf(paste0("m(h | 整備率) − m(0 | 整備率)。海岸距離・森林率は標本平均に固定。",
                                 "灰色の帯（h > %g）に入る観測は標本の %.1f%%"),
                          HP95, SHARE_ABOVE),
       x = "登熟期の HD35（日最高気温 35℃以上の日数）", y = "予測収量変化（%）") +
  thm
ggsave(file.path(FIGS, "fig_t31_quartile.png"), p1, width = 12.6, height = 8.6,
       dpi = 200, bg = SURF)
cat(sprintf("\n  -> %s\n", file.path(FIGS, "fig_t31_quartile.png")))

# ----- 図2：2つの微分 --------------------------------------------------------
mklab <- function(dt) {
  z <- dt[h == HMAX, .(形, y0 = pc(est))][order(y0)]
  z[, y := y0]; gp <- 0.055 * diff(range(pc(dt$est)))
  for (i in seq_len(nrow(z))[-1]) if (z$y[i] - z$y[i - 1] < gp) z$y[i] <- z$y[i - 1] + gp
  z[, h := HMAX][]
}
dmdc[, 形 := factor(形, levels = NMS)]; d2[, 形 := factor(形, levels = NMS)]
labA <- mklab(dmdc); labB <- mklab(d2)
xq <- -Dq / D2q; xs <- crs[量 == "d[m(h)-m(0)]/dc（高温被害への効き）" & 形 == NMS[["spl"]], 反転h]

pA <- ggplot() +
  geom_hline(yintercept = 0, colour = INK, linewidth = 0.6) +
  annotate("point", x = c(xq, xs), y = 0, size = 4, shape = 21,
           fill = SURF, colour = INK, stroke = 1.2) +
  # **プロット内テキストに Markdown を書かない**（初稿は ** がそのまま描画された）
  annotate("text", x = 0.6, y = 0.92 * max(pc(dmdc$est)),
           label = sprintf("高温被害への効きがプラスに変わるのは %.2f〜%.2f 日。\nビンも 10/11 日の境界で変わる —— 用量3形が一致する",
                           min(xq, xs), max(xq, xs)),
           hjust = 0, vjust = 1, family = FONT, size = 5.2, colour = INK,
           lineheight = 1.2) +
  geom_step(data = dmdc[key_ == "bin"], aes(h, pc(est), colour = 形, linetype = 形),
            linewidth = 1.4, direction = "hv") +
  geom_line(data = dmdc[key_ != "bin"], aes(h, pc(est), colour = 形, linetype = 形),
            linewidth = 1.4) +
  geom_text(data = labA, aes(x = h + 0.6, y = y, label = 形, colour = 形),
            hjust = 0, family = FONT, size = 5.4, fontface = "bold") +
  scale_colour_manual(values = SCOL) + scale_linetype_manual(values = SLTY) +
  scale_x_continuous(breaks = c(0, KNOT, 15, HMAX), limits = XLIM, expand = c(0, 0)) +
  scale_y_continuous(labels = function(x) sprintf("%+.0f%%", x)) +
  labs(title = "(A) 整備率が高温被害をどれだけ動かすか　∂[m(h) − m(0)]/∂c",
       subtitle = "整備率 1 単位あたり。年 × 整備率の水準項は m(h) − m(0) の差で消えるので入らない",
       x = NULL, y = "変化（%／整備率1単位）") +
  thm + theme(legend.position = "none")

pB <- ggplot() +
  geom_hline(yintercept = 0, colour = INK, linewidth = 0.6) +
  annotate("point", x = hs, y = 0, size = 4, shape = 21,
           fill = SURF, colour = INK, stroke = 1.2) +
  annotate("text", x = 0.6, y = 0.95 * max(pc(d2$est)),
           label = sprintf("T22 の h* = %.2f 日。\n「符号反転」と呼ばれてきたのは (A) ではなく、こちらである", hs),
           hjust = 0, vjust = 1, family = FONT, size = 5.2, colour = INK,
           lineheight = 1.2) +
  geom_step(data = d2[key_ == "spl"], aes(h, pc(est), colour = 形, linetype = 形),
            linewidth = 1.4, direction = "hv") +
  geom_line(data = d2[key_ != "spl"], aes(h, pc(est), colour = 形, linetype = 形),
            linewidth = 1.4) +
  geom_text(data = labB, aes(x = h + 0.6, y = y, label = 形, colour = 形),
            hjust = 0, family = FONT, size = 5.4, fontface = "bold") +
  scale_colour_manual(values = SCOL) + scale_linetype_manual(values = SLTY) +
  scale_x_continuous(breaks = c(0, KNOT, 15, HMAX), limits = XLIM, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(-0.6, 0.8, by = 0.2),
                     labels = function(x) sprintf("%+.1f%%", x)) +
  labs(title = "(B) 高温の限界被害の緩和　∂²m/∂h∂c = δ(h)",
       subtitle = "用量ビンはこの量を持たない（階段の微分は節点の点質量）ので描いていない",
       x = "登熟期の HD35（日）", y = "変化（%／日・整備率1単位）") +
  thm + theme(legend.position = "none")

p2 <- plot_grid(pA, pB, ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 1))
ggsave(file.path(FIGS, "fig_t31_crosspartial.png"), p2, width = 12.6, height = 10.4,
       dpi = 200, bg = SURF)
cat(sprintf("  -> %s\n", file.path(FIGS, "fig_t31_crosspartial.png")))

hr("5. 図から読めること（数値は上の表が正本）")
cat(sprintf("・∂[m(h)-m(0)]/∂c が ＋ に変わる用量：二次 %.2f 日、スプライン %.2f 日、ビンは 10/11 日の境界\n",
            xq, xs))
cat(sprintf("  → **用量3形が %.1f〜%.1f 日に収まる。** 線形プールだけは常に ＋（δ̂ = %+.5f）\n",
            min(xq, xs), max(xq, xs), coef(MOD$pool)[["D"]]))
# 低用量域で Q4 が最下位になるのは**用量3形すべて**である（所見5。初稿は二次を落としていた）
lowrev <- q1[h == 5][, .(rev = est[分位 == qsum$ラベル[4]] < est[分位 == qsum$ラベル[1]]), by = .(key_, 形)]
cat(sprintf("・h=5 で Q4 が Q1 より下（整備率が高いほど被害が大きい）な形：%s\n",
            paste(lowrev[rev == TRUE, 形], collapse = "・")))
cat(sprintf("・∂²m/∂h∂c が ＋ に変わる用量：二次 %.2f 日（= T22 の h*）、スプラインは節点 %g 日で飛ぶ\n",
            hs, KNOT[1]))
cat("  → **(A) と (B) は別の量で、別の場所で反転する。「5.62 日で符号反転」は (B) の話である**\n")
cat("\n完了。\n")
