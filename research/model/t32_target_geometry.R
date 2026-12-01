# =============================================================================
# T32: シナリオ型 target の幾何 —— theta_Q(Delta) は「弦の落差」の Q 平均である
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t32_target_geometry.R
#
# 入力 : research/model/kanto_panel_2000_2023.csv
#        results/city_coastdist.csv / city_forest.csv
#        research/model/output/{t27_theta,t23_q_invariance,t23_q_distributions,
#                               t23_bin_stuck}.csv（検算用。**4本とも無いと落ちる**）
# 出力 : research/model/output/t32_{rise,theta,stuck,chords,checks}.csv
#        research/slides/figs/fig_t32_chords.png
#        research/slides/figs/fig_t32_rise.png
#
# -----------------------------------------------------------------------------
# 何を見せる図か
# -----------------------------------------------------------------------------
# T23 の target は
#     theta_Q(Delta) = E_Q[ m(h+Delta, c, X) - m(h, c, X) ]
# である。**幾何的には、観測ごとに m の弦を h から h+Delta に張り、その「落差」を
# Q で平均したもの**にすぎない。ここから T23 の主要な結果が全部見える。
#
#   図1  弦そのもの。**線形プールではどの h から張っても落差が同じ**
#        → だから Q を替えても答えが動かない（T23 の「代数から出た」結果の絵）
#   図2  落差を h の関数として描いた r(h) と、Q の重みの置かれ方
#        → theta_Q = ∫ r dQ。**r が平らなら Q は効かない**
#
# **r(h) = 0 になる区間が用量ビンに構造的に現れる**（h と h+Delta が同じビンに入る
# ところ）。Delta=3 では h ∈ {6,7} と h >= 11 がそれで、Q_2010 の 49% が動かない
# という T23 §0-3 の診断Bは、この図の上では「平らな床」として見える。
#
# -----------------------------------------------------------------------------
# 推定は何も新しくしない
# -----------------------------------------------------------------------------
# theta は設計行列の差 (X(h+Delta) - X(h)) の Q 平均と係数の内積なので、
# 点推定・se が各スペック自身のクラスター VCV から出る（T23・T27・T30・T31 と同じ）。
# 検算1 は **36通り（4形 × 3Q × 3Delta）すべてで t27_theta.csv を再現する**ことを
# 要求する —— 「弦の落差の平均」という読みが T23 の theta と**同じ量**であることの確認。
# =============================================================================

suppressMessages({
  library(fixest); library(data.table); library(ggplot2); library(cowplot)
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
BRK  <- c(-1, 0, 2, 5, 10, Inf); BLAB <- c("b0", "b1_2", "b3_5", "b6_10", "b11p")
KNOT <- c(3, 6, 11)
DELTAS <- c(1, 3, 6); DMAIN <- 3; NTOP <- 5
HMAX <- 20; CRIT <- 1.96; XLIM <- c(-0.6, HMAX + 7.6)

sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }
hr <- function(t) cat("\n", strrep("=", 78), "\n", t, "\n", strrep("=", 78), "\n", sep = "")

# =============================================================================
# 1. 標本（T27・T30・T31 と同一）
# =============================================================================
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CD, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d <- merge(d, fread(FR, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")
cs <- unique(d[, .(city_id, coast, forest)])
for (v in c("coast", "forest")) {
  mu <- mean(cs[[v]]); sg <- sd(cs[[v]]); set(d, j = v, value = (d[[v]] - mu) / sg) }
vv <- c("log_yield", HEAT, "consol30", "coast", "forest", CTRL, "city_id", "year")
s  <- d[complete.cases(d[, ..vv])]
s[, h := get(HEAT)]
s[, gkey := as.character(year)]
keys <- sort(unique(s$gkey)); K <- length(keys); N <- nrow(s); G <- uniqueN(s$city_id)

# h から作られる列を**まとめて作る関数**にしておく（h をずらした複製に同じ式を当てる）
SPL  <- c("sp1", sprintf("sp%d", seq_along(KNOT) + 1))
BNZ  <- BLAB[-1]; TAGS <- c("", "c", "k", "f")
build_h <- function(dt, hvec) {
  z <- copy(dt)
  set(z, j = "h", value = hvec)
  M <- list(rep(1, nrow(z)), z$consol30, z$coast, z$forest)
  set(z, j = "D",  value = z$h * z$consol30); set(z, j = "G",  value = z$h * z$coast)
  set(z, j = "F_", value = z$h * z$forest);   set(z, j = "h2", value = z$h^2)
  set(z, j = "D2", value = z$h^2 * z$consol30); set(z, j = "G2", value = z$h^2 * z$coast)
  set(z, j = "F2", value = z$h^2 * z$forest)
  hb <- as.character(cut(z$h, breaks = BRK, labels = BLAB))
  for (ti in seq_along(TAGS)) for (b in BNZ)
    set(z, j = paste0("B", TAGS[ti], "_", b), value = M[[ti]] * as.integer(hb == b))
  set(z, j = "sp1", value = z$h)
  for (m in seq_along(KNOT)) set(z, j = sprintf("sp%d", m + 1), value = pmax(z$h - KNOT[m], 0))
  for (ti in seq_along(TAGS)) if (TAGS[ti] != "") for (v in SPL)
    set(z, j = paste0(TAGS[ti], v), value = M[[ti]] * z[[v]])
  set(z, j = "hb_", value = hb)
  z[]
}
lv <- character(0)
for (v in c("consol30", "coast", "forest")) for (k in keys[-1]) {
  n <- sprintf("L%s_%s", v, k); set(s, j = n, value = s[[v]] * as.integer(s$gkey == k))
  lv <- c(lv, n) }
s <- build_h(s, s$h)

ffe <- function(r) as.formula(sprintf("log_yield ~ %s | city_id + year",
                                      paste(r, collapse = " + ")))
binnm <- function(t_) paste0("B", t_, "_", BNZ); splnm <- function(t_) paste0(t_, SPL)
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
CBAR <- mean(s$consol30); KBAR <- mean(s$coast); FBAR <- mean(s$forest)

# =============================================================================
# 2. Q と、観測ごとの「弦の落差」
# -----------------------------------------------------------------------------
# theta_Q(Delta) = mean_{i in Q} [ (x_i(h_i+Delta) - x_i(h_i))' b ]
# lv・CTRL は h を含まないので差でちょうど消える（検算で確かめる）。
# =============================================================================
# HMAX は図の右端と下段の「20+」バケットに効く固定値なので、標本に当てて止める。
cov_ <- mean(s$h <= HMAX)
if (cov_ < 0.98)
  stop(sprintf("HMAX = %g の被覆が %.3f に落ちた（描画範囲を見直すこと）", HMAX, cov_))
cat(sprintf("標本 %d行 / %d市町村 / %d年。h<=%g の被覆 %.1f%%\n", N, G, K, HMAX, 100 * cov_))

yr_top <- s[, .(mh = mean(h)), by = year][order(-mh)][1:NTOP, year]
QIDX <- list(Q_hist = seq_len(N), Q_2010 = which(s$year == 2010),
             Q_top5 = which(s$year %in% yr_top))
hr("1. Q の定義")
qd <- rbindlist(lapply(names(QIDX), function(q) { i <- QIDX[[q]]
  data.table(Q = q, n = length(i), 平均HD35 = mean(s$h[i]), 中央値 = median(s$h[i]),
             ゼロ率 = mean(s$h[i] == 0), 平均整備率 = mean(s$consol30[i])) }))
print(qd[, .(Q, n, 平均HD35 = round(平均HD35, 4), 中央値,
             ゼロ率 = sprintf("%.1f%%", 100 * ゼロ率),
             平均整備率 = round(平均整備率, 4))], row.names = FALSE)

dX <- function(Dl) { a <- build_h(s, s$h + Dl)
  lapply(names(RSET), function(j)
    as.matrix(a[, RSET[[j]], with = FALSE]) - as.matrix(s[, RSET[[j]], with = FALSE])) }
DXS <- lapply(DELTAS, dX); names(DXS) <- as.character(DELTAS)
for (dl in names(DXS)) names(DXS[[dl]]) <- names(RSET)

theta <- rbindlist(lapply(as.character(DELTAS), function(dl)
  rbindlist(lapply(names(QIDX), function(q) rbindlist(lapply(names(RSET), function(j) {
    a <- colMeans(DXS[[dl]][[j]][QIDX[[q]], , drop = FALSE])
    e <- sum(a * coef(MOD[[j]])); v <- drop(t(a) %*% VC[[j]] %*% a)
    data.table(Q = q, Delta = as.integer(dl), key_ = j, 形 = NMS[[j]],
               theta = e, se = sqrt(max(v, 0)))
  }))))))
theta[, `:=`(t = theta / se, lo = theta - CRIT * se, hi = theta + CRIT * se)]
sv(theta, "t32_theta")

hr("2. theta_Q(3)（%＝対数収量の変化）と、Q 間の幅")
pv <- dcast(theta[Delta == DMAIN], 形 + key_ ~ Q, value.var = "theta")
pv[, `Q間の幅_pt` := 100 * (pmax(Q_hist, Q_2010, Q_top5) - pmin(Q_hist, Q_2010, Q_top5))]
print(pv[match(names(NMS), key_), .(形,
        Q_hist = sprintf("%+.3f%%", 100 * Q_hist), Q_2010 = sprintf("%+.3f%%", 100 * Q_2010),
        Q_top5 = sprintf("%+.3f%%", 100 * Q_top5),
        `Q間の幅` = sprintf("%.4f %%pt", Q間の幅_pt))], row.names = FALSE)

# =============================================================================
# 3. 落差を h の関数に：r(h) = m(h+Delta) - m(h)（修飾は標本平均に固定）
# =============================================================================
zero_a <- function(j) setNames(numeric(length(RSET[[j]])), RSET[[j]])
a_m <- function(j, h) { a <- zero_a(j)
  bb <- as.character(cut(h, breaks = BRK, labels = BLAB)); sp <- c(h, pmax(h - KNOT, 0))
  if (j == "pool") a[c("h", "D", "G", "F_")] <- h * c(1, CBAR, KBAR, FBAR)
  else if (j == "quad") { a[c("h", "D", "G", "F_")] <- h * c(1, CBAR, KBAR, FBAR)
                          a[c("h2", "D2", "G2", "F2")] <- h^2 * c(1, CBAR, KBAR, FBAR) }
  else if (j == "bin") { if (bb != "b0")
      a[paste0(c("B_", "Bc_", "Bk_", "Bf_"), bb)] <- c(1, CBAR, KBAR, FBAR) }
  else for (m in seq_along(SPL))
      a[paste0(c("", "c", "k", "f"), SPL[m])] <- sp[m] * c(1, CBAR, KBAR, FBAR)
  a }
rise <- function(j, h, Dl) { a <- a_m(j, h + Dl) - a_m(j, h)
  c(est = sum(a * coef(MOD[[j]])), se = sqrt(max(drop(t(a) %*% VC[[j]] %*% a), 0))) }

# **不等式が要求するのは Q の台の上の max/min であって、作図範囲ではない**（所見1）。
# obs_HD35 は最大 HSUP 日まで実在し、HMAX=20 はあくまで図の右端である。
# 二次の r(h) は h の一次関数なので、20 で切ると幅が過小評価される。
HSUP <- max(s$h)
HG <- sort(unique(c(seq(0, HSUP, by = 0.25), KNOT, 1, 2, 5, 6, 7, 10, 11, HSUP)))
HG <- HG[HG >= 0 & HG <= HSUP]
rs <- rbindlist(lapply(names(RSET), function(j) rbindlist(lapply(HG, function(h) {
  z <- rise(j, h, DMAIN)
  data.table(key_ = j, 形 = NMS[[j]], h = h, Delta = DMAIN,
             est = z[["est"]], se = z[["se"]]) }))))
rs[, `:=`(lo = est - CRIT * se, hi = est + CRIT * se)]
sv(rs, "t32_rise")

# **不等式を立てるのは観測レベルの落差 r_i である**（所見2）。
# theta_Q = E_Q[r_i] なので |theta_Q - theta_Q'| <= max_i r_i - min_i r_i。
# 図の r(h) は修飾変数を標本平均に固定した **h 方向の断面**にすぎず、
# プールではこれが定数（幅 0）だが、r_i は c_i・coast_i・forest_i で散らばる。
# **幅 0 の断面に不等式を当てると、プール行（theta の Q 間幅 0.0141 > 0）で破れる。**
ri <- rbindlist(lapply(names(RSET), function(j) {
  v <- drop(DXS[[as.character(DMAIN)]][[j]] %*% coef(MOD[[j]]))
  data.table(key_ = j, 形 = NMS[[j]], 観測幅_pt = 100 * (max(v) - min(v))) }))

hr("3. 落差の幅：(a) h 方向の断面（修飾は標本平均） と (b) 観測レベル r_i（%pt）")
rw <- rs[, .(最小 = min(est), 最大 = max(est), 幅_pt = 100 * (max(est) - min(est))),
         by = .(key_, 形)]
rw <- merge(rw, ri[, .(key_, 観測幅_pt)], by = "key_")
rw <- merge(rw, pv[, .(key_, Q間の幅_pt)], by = "key_")[match(names(NMS), key_)]
print(rw[, .(形, `断面の幅` = sprintf("%.4f", 幅_pt), `観測幅` = sprintf("%.4f", 観測幅_pt),
             `θ の Q 間幅` = sprintf("%.4f", Q間の幅_pt),
             `不等式` = fifelse(Q間の幅_pt <= 観測幅_pt + 1e-12, "満たす", "**破れ**"))],
      row.names = FALSE)
stopifnot(all(rw$Q間の幅_pt <= rw$観測幅_pt + 1e-12))
cat(sprintf("\n→ **線形プールの断面は h について厳密に定数**（幅 %.1e）。だから\n",
            rw[key_ == "pool", 幅_pt] / 100))
cat("  **曝露分布のシナリオを替えても theta は動かない。** それでも 0 にならないのは、\n")
cat("  Q どうしで整備率・海岸距離・森林率の**構成**が違うからである（観測幅を参照）\n")

# ----- ビンが「動かない」区間 ------------------------------------------------
stuck <- rbindlist(lapply(names(QIDX), function(q) { i <- QIDX[[q]]
  a <- build_h(s, s$h + DMAIN)
  data.table(Q = q, n = length(i), 動かない比率 = mean(a$hb_[i] == s$hb_[i]),
             b11p内に留まる_標本比 = mean(a$hb_[i] == "b11p" & s$hb_[i] == "b11p")) }))
sv(stuck, "t32_stuck")
hr("4. 用量ビンで h と h+3 が同じビンに入る観測（= 追加損失を記録できない）")
print(stuck[, .(Q, n, 動かない = sprintf("%.1f%%", 100 * 動かない比率),
                うちb11p内 = sprintf("%.1f%%", 100 * b11p内に留まる_標本比))],
      row.names = FALSE)
hstuck <- rs[key_ == "bin" & abs(est) < 1e-12 & h == round(h), h]
hb_ <- hstuck[hstuck <= max(BRK[is.finite(BRK)])]      # 有限ビンの中の飛び石
cat(sprintf("r(h) = 0 になる整数 h：%s、および %g 以上すべて（最上位ビンが開区間だから。\n",
            paste(hb_, collapse = ", "), min(hstuck[hstuck > max(hb_)])))
cat(sprintf("  標本の h は最大 %g 日まで実在する）\n", HSUP))

# =============================================================================
# 4. 検算（5本）
# =============================================================================
hr("5. 検算")
chk <- list()

# 検算1（本丸）：36通りすべてで t27_theta.csv を再現する
th <- fread(file.path(OUT, "t27_theta.csv"), encoding = "UTF-8")[key_ %in% names(RSET)]
cm <- merge(theta, th[, .(Q, Delta, key_, theta_ref = theta, se_ref = se)],
            by = c("Q", "Delta", "key_"))
chk[[1]] <- data.table(検算 = "1 theta = t27_theta（36通り）",
                       対象 = sprintf("%s %s D=%d", cm$key_, cm$Q, cm$Delta),
                       値 = cm$theta, 基準 = cm$theta_ref, 誤差 = abs(cm$theta - cm$theta_ref))
cat(sprintf("検算1  %d 通りを再現。theta の誤差 <= %.1e、se の誤差 <= %.1e\n",
            nrow(cm), max(abs(cm$theta - cm$theta_ref)), max(abs(cm$se - cm$se_ref))))
stopifnot(nrow(cm) == length(RSET) * length(QIDX) * length(DELTAS),
          max(abs(cm$theta - cm$theta_ref)) < 1e-12, max(abs(cm$se - cm$se_ref)) < 1e-12)

# 検算2：プールの r(h) は h について厳密に定数
rp <- rs[key_ == "pool"]
chk[[2]] <- data.table(検算 = "2 プールの r(h) は定数", 対象 = "max-min",
                       値 = max(rp$est) - min(rp$est), 基準 = 0,
                       誤差 = max(rp$est) - min(rp$est))
cat(sprintf("検算2  プールの r(h) の max-min = %.1e（定義から 0。落ちるなら荷重の作りが違う）\n",
            max(rp$est) - min(rp$est)))
stopifnot(max(rp$est) - min(rp$est) < 1e-15)

# 検算3：Q の記述統計が t23_q_distributions.csv を再現
qr_ <- fread(file.path(OUT, "t23_q_distributions.csv"), encoding = "UTF-8")
cq <- merge(qd, qr_[, .(Q, n_ref = n, mh_ref = 平均HD35, c_ref = 平均整備率)], by = "Q")
chk[[3]] <- data.table(検算 = "3 Q の記述統計 = t23", 対象 = cq$Q,
                       値 = cq$平均HD35, 基準 = cq$mh_ref, 誤差 = abs(cq$平均HD35 - cq$mh_ref))
cat(sprintf("検算3  平均HD35 の誤差 <= %.1e、平均整備率 <= %.1e、n は %s\n",
            max(abs(cq$平均HD35 - cq$mh_ref)), max(abs(cq$平均整備率 - cq$c_ref)),
            if (all(cq$n == cq$n_ref)) "一致" else "**不一致**"))
stopifnot(all(cq$n == cq$n_ref), max(abs(cq$平均HD35 - cq$mh_ref)) < 1e-12,
          max(abs(cq$平均整備率 - cq$c_ref)) < 1e-12)   # 所見6：印字だけでは止まらなかった

# 検算4：ビンの「動かない比率」が t23_bin_stuck.csv を再現
bs <- fread(file.path(OUT, "t23_bin_stuck.csv"), encoding = "UTF-8")
cb <- merge(stuck, bs[, .(Q, ref = 動かない比率)], by = "Q")
chk[[4]] <- data.table(検算 = "4 動かない比率 = t23", 対象 = cb$Q,
                       値 = cb$動かない比率, 基準 = cb$ref,
                       誤差 = abs(cb$動かない比率 - cb$ref))
print(chk[[4]][, .(Q = 対象, 本図 = sprintf("%.4f", 値), t23 = sprintf("%.4f", 基準),
                   誤差 = formatC(誤差, format = "e", digits = 1))], row.names = FALSE)
stopifnot(max(chk[[4]]$誤差) < 1e-12)

# 検算5：プールの Q 間の幅が t23_q_invariance.csv を再現
qi <- fread(file.path(OUT, "t23_q_invariance.csv"), encoding = "UTF-8")
w_mine <- pv[key_ == "pool", Q間の幅_pt]
w_ref  <- 100 * (max(qi$theta_pool) - min(qi$theta_pool))
chk[[5]] <- data.table(検算 = "5 プールの Q 間の幅 = t23", 対象 = "%pt",
                       値 = w_mine, 基準 = w_ref, 誤差 = abs(w_mine - w_ref))
cat(sprintf("検算5  プールの Q 間の幅 = %.4f %%pt（t23 は %.4f、誤差 %.1e）\n",
            w_mine, w_ref, abs(w_mine - w_ref)))
stopifnot(abs(w_mine - w_ref) < 1e-10)

# 検算6：図の荷重生成器 a_m が、theta 側の基底生成 build_h と同じ基底を作るか
# **a_m は build_h の別実装である**（所見4）。検算1-5 は theta 側しか通らないので、
# TAGS や BRK・KNOT を動かすと検算は全部通ったまま**図と幅の表だけ黙って古くなる**。
# 修飾変数を標本平均に置いた1行で突き合わせれば、その経路が閉じる。
one <- copy(s[1])
set(one, j = "consol30", value = CBAR); set(one, j = "coast", value = KBAR)
set(one, j = "forest", value = FBAR)      # lv・CTRL は h を含まないので差で消える
hchk <- c(0, 1, 2.5, 3, 6, 10, 11, 15, HMAX)
e6 <- rbindlist(lapply(names(RSET), function(j) rbindlist(lapply(hchk, function(h) {
  d <- as.matrix(build_h(one, h + DMAIN)[, RSET[[j]], with = FALSE]) -
       as.matrix(build_h(one, h)[, RSET[[j]], with = FALSE])
  data.table(key_ = j, h = h, 値 = sum(d * coef(MOD[[j]])),
             基準 = rise(j, h, DMAIN)[["est"]]) }))))
e6[, 誤差 := abs(値 - 基準)]
chk[[6]] <- data.table(検算 = "6 a_m = build_h（図の基底。推定値に依存しない）",
                       対象 = sprintf("%s h=%g", e6$key_, e6$h),
                       値 = e6$値, 基準 = e6$基準, 誤差 = e6$誤差)
cat(sprintf("検算6  図の a_m と theta 側の build_h が %d 点で一致。誤差 <= %.1e\n",
            nrow(e6), max(e6$誤差)))
stopifnot(max(e6$誤差) < 1e-12)

chkd <- rbindlist(chk); sv(chkd, "t32_checks")
cat(sprintf("\n検算6本すべて通過（最大誤差 %.1e）。**うち検算1・3・4・5 の4本が既存出力との\n",
            max(chkd$誤差)))
cat("  突き合わせ。検算2・6 は推定値に依存しない構成の検査である（プールの r が h に\n")
cat("  依存しないのは代数的に確実、検算6 は図と theta が同じ基底を使っているかの確認）。\n")
cat("  **検算1 が本丸で、「弦の落差の Q 平均」という読みが T23/T27 の theta と同じ量で\n")
cat("  あることを 36通りで確かめている。**\n")

# =============================================================================
# 5. 作図
# =============================================================================
BLUE <- "#2a78d6"; RED <- "#e34948"; GREEN <- "#2e8b57"
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRID <- "#e1e0d9"; BASE <- "#c3c2b7"; SURF <- "#ffffff"; FONT <- "Yu Gothic"
SCOL <- setNames(c(INK, BLUE, RED, GREEN), NMS)
SLTY <- setNames(c("longdash", "solid", "solid", "twodash"), NMS)
thm <- theme_minimal(base_family = FONT, base_size = 17) +
  theme(plot.background = element_rect(fill = SURF, colour = NA),
        panel.background = element_rect(fill = SURF, colour = NA),
        panel.grid.major.y = element_line(colour = GRID, linewidth = 0.35),
        panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        axis.line.x = element_line(colour = BASE, linewidth = 0.5),
        axis.ticks = element_blank(),
        axis.text = element_text(colour = INK2, size = 16),
        axis.title.x = element_text(colour = MUTED, size = 15),
        axis.title.y = element_text(colour = MUTED, size = 15, margin = margin(r = 10)),
        plot.title = element_text(colour = INK, size = 21, face = "bold", hjust = 0),
        plot.subtitle = element_text(colour = INK2, size = 16, hjust = 0),
        strip.text = element_text(colour = INK, size = 17, face = "bold", hjust = 0),
        legend.position = "none", plot.margin = margin(10, 16, 6, 10))
pc <- function(x) 100 * x

# ----- 図1：弦 --------------------------------------------------------------
HC <- c(1, 6, 15)                       # 弦を張る h。事前に決める（t を見ていない）
mval <- function(j, h) sum(a_m(j, h) * coef(MOD[[j]]))
crv <- rbindlist(lapply(c("pool", "spl"), function(j) rbindlist(lapply(HG, function(h)
  data.table(key_ = j, 形 = NMS[[j]], h = h, y = pc(mval(j, h)))))))
chd <- rbindlist(lapply(c("pool", "spl"), function(j) rbindlist(lapply(HC, function(h)
  data.table(key_ = j, 形 = NMS[[j]], h0 = h, h1 = h + DMAIN,
             y0 = pc(mval(j, h)), y1 = pc(mval(j, h + DMAIN)))))))
chd[, `:=`(落差 = y1 - y0, ラベル = sprintf("%+.3f%%", y1 - y0))]
sv(chd, "t32_chords")
crv[, 形 := factor(形, levels = NMS[c("pool", "spl")])]
chd[, 形 := factor(形, levels = NMS[c("pool", "spl")])]

p1 <- ggplot() +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.5) +
  geom_line(data = crv, aes(h, y, colour = 形, linetype = 形), linewidth = 1.3) +
  geom_segment(data = chd, aes(x = h0, xend = h1, y = y0, yend = y0),
               colour = MUTED, linewidth = 0.5, linetype = "dotted") +
  geom_segment(data = chd, aes(x = h1, xend = h1, y = y0, yend = y1),
               colour = INK, linewidth = 1.3) +
  geom_segment(data = chd, aes(x = h0, xend = h1, y = y0, yend = y1),
               colour = INK, linewidth = 0.7, alpha = 0.7) +
  geom_point(data = chd, aes(h0, y0), size = 2.6, colour = INK) +
  geom_text(data = chd, aes(x = h1 + 0.35, y = (y0 + y1) / 2, label = ラベル),
            hjust = 0, family = FONT, size = 5.2, colour = INK, fontface = "bold") +
  facet_wrap(~ 形, nrow = 1) +
  scale_colour_manual(values = SCOL) + scale_linetype_manual(values = SLTY) +
  scale_x_continuous(breaks = c(0, HC, HC + DMAIN, HMAX), limits = c(0, HMAX),
                     expand = expansion(mult = c(0.04, 0.20))) +
  scale_y_continuous(labels = function(x) sprintf("%+.0f%%", x)) +
  labs(title = sprintf("弦の落差 —— 線形プールでは、どこから %d 日足しても同じだけ下がる", DMAIN),
       # 修飾変数を平均に固定した断面の話である（観測ごとには c_i 等で散らばる）
       subtitle = sprintf("m(h) に h から h+%d の弦を張る。黒い縦棒がその落差。修飾変数は標本平均", DMAIN),
       x = "登熟期の HD35（日）", y = "予測収量変化（%）") +
  thm
ggsave(file.path(FIGS, "fig_t32_chords.png"), p1, width = 12.6, height = 6.2,
       dpi = 200, bg = SURF)
cat(sprintf("\n  -> %s\n", file.path(FIGS, "fig_t32_chords.png")))

# ----- 図2：r(h) と Q の重み -------------------------------------------------
rs[, 形 := factor(形, levels = NMS)]
labR <- rs[h == HMAX, .(形, y0 = pc(est))][order(y0)]
labR[, y := y0]; gp <- 0.07 * diff(range(pc(rs[h <= HMAX]$est)))
for (i in seq_len(nrow(labR))[-1])
  if (labR$y[i] - labR$y[i - 1] < gp) labR$y[i] <- labR$y[i - 1] + gp
rsfig <- rs[h <= HMAX]            # 図の右端は HMAX。幅の表は rs（台全体）を使う
pA <- ggplot() +
  geom_hline(yintercept = 0, colour = INK, linewidth = 0.6) +
  geom_step(data = rsfig[key_ == "bin"], aes(h, pc(est), colour = 形, linetype = 形),
            linewidth = 1.4, direction = "hv") +
  geom_line(data = rsfig[key_ != "bin"], aes(h, pc(est), colour = 形, linetype = 形),
            linewidth = 1.4) +
  geom_text(data = labR, aes(x = HMAX + 0.6, y = y, label = 形, colour = 形),
            hjust = 0, family = FONT, size = 5.3, fontface = "bold") +
  annotate("segment", x = 12.6, xend = 12.6, y = -0.50, yend = -0.03,
           colour = RED, linewidth = 0.5) +
  annotate("text", x = 12.3, y = -0.56, hjust = 0, vjust = 1, family = FONT,
           size = 5.0, colour = RED,
           label = "用量ビンは h ≧ 11 で落差ゼロ\nh と h+3 が同じビンに入り、\n追加の損失を記録できない") +
  scale_colour_manual(values = SCOL) + scale_linetype_manual(values = SLTY) +
  scale_x_continuous(breaks = c(0, KNOT, 15, HMAX), limits = XLIM, expand = c(0, 0)) +
  scale_y_continuous(labels = function(x) sprintf("%+.1f%%", x)) +
  labs(title = "θ は落差の Q 平均。この断面が平らなら、曝露分布を替えても動かない",
       subtitle = sprintf(paste("r(h) = m(h+%d) − m(h)、修飾変数は標本平均に固定した断面。",
                                "θ_Q は観測ごとの修飾変数で計算する（検算1）"), DMAIN),
       x = NULL, y = "落差（%）") + thm

sup <- rbindlist(lapply(c("Q_hist", "Q_2010"), function(q)
  data.table(Q = q, h = pmin(floor(s$h[QIDX[[q]]]), HMAX))))[
  , .(share = as.numeric(.N)), by = .(Q, h)][, share := share / sum(share), by = Q][]
# **直書きしない**（T31 所見3）。パネルが入れ替われば凡例が黙って嘘になる。
QLB <- setNames(sprintf("%s（平均 %.2f 日）", c("Q_hist 全標本", "Q_2010 2010年"),
                        qd[match(c("Q_hist", "Q_2010"), Q), 平均HD35]),
                c("Q_hist", "Q_2010"))
sup[, Ql := factor(QLB[Q], levels = QLB)]
pB <- ggplot(sup, aes(h, 100 * share, fill = Ql)) +
  geom_col(position = position_dodge(width = 0.82), width = 0.78) +
  scale_fill_manual(values = c(BASE, "#1b64be")) +
  scale_x_continuous(breaks = c(0, KNOT, 15, HMAX), limits = XLIM,
                     labels = c("0", as.character(KNOT), "15", paste0(HMAX, "+")),
                     expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0, 15, 30)) +
  labs(x = "登熟期の HD35（日最高気温 35℃以上の日数。整数に丸め、20 以上は 20+）",
       y = "重み（%）") +
  thm + theme(legend.position = "top", legend.title = element_blank(),
              legend.text = element_text(colour = INK2, size = 15),
              plot.margin = margin(0, 16, 8, 10))
p2 <- plot_grid(pA, pB, ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 0.46))
ggsave(file.path(FIGS, "fig_t32_rise.png"), p2, width = 12.6, height = 8.8,
       dpi = 200, bg = SURF)
cat(sprintf("  -> %s\n", file.path(FIGS, "fig_t32_rise.png")))

hr("6. 図から読めること（数値は上の表が正本）")
cat(sprintf("・線形プールの落差は h によらず %+.3f%%（r(h) の幅 = %.1e）\n",
            pc(rs[key_ == "pool", est][1]), rs[key_ == "pool", max(est) - min(est)]))
cat(sprintf("  → Q を替えても theta は %.4f %%pt しか動かない（平均曝露は %.2f → %.2f 日と%.1f倍違う）\n",
            pv[key_ == "pool", Q間の幅_pt], qd[Q == "Q_hist", 平均HD35],
            qd[Q == "Q_2010", 平均HD35],
            qd[Q == "Q_2010", 平均HD35] / qd[Q == "Q_hist", 平均HD35]))
for (j in c("quad", "bin", "spl"))
  cat(sprintf("・%s の落差の幅は %.3f %%pt、theta の Q 間の幅は %.4f %%pt\n",
              NMS[[j]], rw[key_ == j, 幅_pt], pv[key_ == j, Q間の幅_pt]))
cat("\n・**断面の**振れ幅と theta の Q 感度の比（プールは分母が 0 なので除く）\n")
cat("  不等式の分母は観測幅のほうだが、曝露分布への感度を見るならこちらである\n")
rt <- merge(rw[, .(key_, 形, 幅_pt)], pv[, .(key_, Q間の幅_pt)], by = "key_")
rt <- rt[key_ != "pool"][match(c("quad", "bin", "spl"), key_)]
rt[, 比 := Q間の幅_pt / 幅_pt]
print(rt[, .(形, `r の幅` = sprintf("%.4f", 幅_pt), `θ の幅` = sprintf("%.4f", Q間の幅_pt),
             比 = sprintf("%.2f", 比))], row.names = FALSE)
cat(sprintf("  → 比は %.2f〜%.2f（%.1f 倍の開き）。**不等式が保証するのは比 <= 1 だけなので、\n",
            min(rt$比), max(rt$比), max(rt$比) / min(rt$比)))
cat("  この値が揃うことに理論的な裏づけは無い。標本のこの3つの Q での観察である**\n")

cat("\n・同じ Q の中で、形をまたぐ食い違いはどれだけか\n")
fs <- theta[Delta == DMAIN, .(最小 = min(theta), 最大 = max(theta),
                              幅_pt = 100 * (max(theta) - min(theta)),
                              倍率 = max(abs(theta)) / min(abs(theta))), by = Q]
print(fs[, .(Q, 最小 = sprintf("%+.3f%%", 100 * 最小), 最大 = sprintf("%+.3f%%", 100 * 最大),
             `形をまたぐ幅` = sprintf("%.4f %%pt", 幅_pt), 倍率 = sprintf("%.1f 倍", 倍率))],
      row.names = FALSE)
cat(sprintf("  → 形をまたぐ幅の最大 %.4f %%pt は、Q をまたぐ幅の最大 %.4f %%pt の %.1f 倍\n",
            max(fs$幅_pt), max(pv$Q間の幅_pt), max(fs$幅_pt) / max(pv$Q間の幅_pt)))

cat("\n完了。\n")
