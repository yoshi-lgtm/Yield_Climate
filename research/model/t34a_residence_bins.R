# =============================================================================
# T34a: 滞在時間ビンを関数形として使う（方針文書 261206 §5.1 第1段a・§5.3）
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t34a_residence_bins.R
#
# 出力 : research/model/output/t34a_{bins,coef,theta,direction,invariance,rank}.csv
#        t34a_{compare,decomp}.csv と t34a_log.txt
#
# -----------------------------------------------------------------------------
# 何を出すか
#
#   log y_it = a_i + t_t + sum_b [beta_b + delta_b c_i + gamma_b coast_i
#                                 + eta_b forest_i] n_itb + X' theta + e_it
#
#   n_itb = obs_bin_b は**その気温帯に滞在した時間**（日単位。日内を正弦で補間して
#   積分したもの）で、これが S&R (2009) の本来の対象である。
#   sum_b n_itb = n_days が**厳密に**成り立つ（検算1）。
#
# -----------------------------------------------------------------------------
# 本体の結果：「HD35 を +3日」は曖昧なのではなく **識別されない**
#
#   方針文書 §5.3 は「『+3日』は分布モデルでは定義できない（どのビンが質量を
#   手放すか言わないと動かせない）」と見込んでいた。**実際はもっと強い。**
#
#   `obs_n_days` は相異値5個で、しかも**市町村内で一定**なので**市町村FE 単独で
#   吸収される**（FE 除去後の sd が厳密に 0。検算2）。sum_b n_b = n_days なので、
#   **FE 除去後のビン15本は和がゼロ** —— 階数は 14/15 である。
#   交差ブロックも同じで、sum_b (n_b c_i) = n_days c_i は
#   「市町村の関数 ＋ consol30 × 年」なので **FE と水準飽和 lv に張られる**
#   （検算2 で残差 1e-12 を確認）。**4ブロックそれぞれが1階数ずつ落ちる。**
#
#   → **この設定では「組み替え（reallocation）」しか識別されない。**（「構造的」とは
#     書かない —— 窓長が市町村ごとに固定長だからであって、年で変わる窓なら総量方向も
#     識別される。2026年12月13日の `/code-review` 所見6。）
#     「総日数を増やす」向き（全1ベクトル）は**設計の零空間に入る**ので、
#     θ は参照ビンの取り方だけで決まる ＝ **データは何も言っていない**。
#     識別されるのは**質量保存の向き（sum_b d_b = 0）だけ**である（検算4）。
#
#   そのうえで、**質量保存の向きの中でも θ は向きで割れる**（§5）。
#   だから「+3日」には **(i) 総量を増やすのか組み替えるのか、(ii) 組み替えなら
#   どこから**、の2つを言う必要がある。(i) は答えが「増やす方は識別されない」で、
#   (ii) は答えが「向きによって θ が変わる」である。
#
#   そして**向きは新しい研究者の自由度にならない** —— 事前登録済みの Q の差
#   （Q_2010 のビン分布 − Q_hist のビン分布）がそのまま「標本内で実際に起きた
#   温暖化」の向きである。
#
# -----------------------------------------------------------------------------
# 推定段から閾値ダイヤルが消える
#
#   35/34/33 のどれを切れ目にするかという選択が**推定には入らない**。
#   ただし**報告されてきた estimand の側に 35 が残る**ので、「HD35 を +3日」を
#   ビン空間で表そうとすると近似になる（検算3）。
#
# 恒等式は閉じない（それは T34b の仕事）
#
#   ビンの切れ目は 12,14,...,32,34,36,38 で **35 を含まない**ので、HD35 は
#   span{n_b} に入らない（検算3 で残差を出す）。恒等式を閉じるには
#   **切れ目に 35 を持つ日数ビン `obs_mb_*`**（S3 が作った）が要る ＝ T34b。
# =============================================================================

suppressMessages({ library(data.table); library(fixest) })
options(width = 200, datatable.print.nrows = 100)

pk <- function(x) x[file.exists(x)][1]
PANEL <- pk(c("research/model/kanto_panel_2000_2023.csv",
              "Yield_Climate/research/model/kanto_panel_2000_2023.csv"))
CD <- pk(c("results/city_coastdist.csv", "Yield_Climate/results/city_coastdist.csv"))
FR <- pk(c("results/city_forest.csv",    "Yield_Climate/results/city_forest.csv"))
stopifnot(!is.na(PANEL), !is.na(CD), !is.na(FR))
OUT <- file.path(dirname(PANEL), "output")
dir.create(OUT, showWarnings = FALSE)

con <- file(file.path(OUT, "t34a_log.txt"), open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)
# トップレベルの on.exit は発火しない（2026年12月13日の `/code-review` 所見9）。
# stopifnot が落ちたときこそログが要るので、error ハンドラで閉じる。
fin <- function() { try(sink(), silent = TRUE); try(close(con), silent = TRUE) }
options(error = function() { fin(); quit(status = 1L, save = "no") })

# --------------------------- 事前に固定する ---------------------------------
CTRL  <- c("GSR_78", "APCP_78")
HEAT  <- "obs_HD35"                 # 比較対象（報告されてきた指標）
DELTA <- 3                          # 「+3日」。T23 と同じ本番値
NTOP  <- 5                          # Q_top5 の本数（T21・T23 と同じ）
BINS <- c("obs_bin_below_12",
          sprintf("obs_bin_%d_%d", seq(12, 36, 2), seq(14, 38, 2)),
          "obs_bin_38plus")
BLAB <- sub("^obs_bin_", "", BINS)
HOT  <- c("34_36", "36_38", "38plus")   # 「高温側」。35 は切れ目でないので近似
HOTC <- paste0("obs_bin_", HOT)          # 列名（HOT はラベル）
REF  <- "22_24"                     # 参照ビン（最頻）。**正規化であって仮定ではない**
REF2 <- "below_12"                  # 参照の取り方に依らないことの確認用

sv <- function(x, nm) {
  p <- file.path(OUT, paste0("t34a_", nm, ".csv")); fwrite(x, p, bom = TRUE)
  cat(sprintf("  書き出し: %s\n", basename(p)))
}
pct <- function(x, k = 3) sprintf(paste0("%+.", k, "f%%"), 100 * x)

# =============================================================================
# 1. 標本
# =============================================================================
cat(strrep("=", 78), "\n1. 標本\n", strrep("=", 78), "\n", sep = "")
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CD, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d <- merge(d, fread(FR, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")
for (v in c("coast", "forest")) set(d, j = v, value = as.numeric(scale(d[[v]])))

vv <- c("log_yield", HEAT, "obs_n_days", BINS, "consol30", "coast", "forest",
        CTRL, "city_id", "year")
s <- d[complete.cases(d[, ..vv]), ..vv]
s[, h := get(HEAT)]
s[, gkey := as.character(year)]
keys <- sort(unique(s$gkey)); K <- length(keys)
N <- nrow(s); G <- uniqueN(s$city_id); K_FE <- G + K - 1
cat(sprintf("分析標本: %d 行 / %d 市町村 / %d 年\n", N, G, K))

lv <- character(0)
for (v in c("consol30", "coast", "forest")) for (k in keys[-1]) {
  n <- sprintf("L%s_%s", v, k)
  set(s, j = n, value = s[[v]] * as.integer(s$gkey == k)); lv <- c(lv, n)
}
TAGS <- c("", "c", "k", "f")
TNAM <- c("主効果", "整備率", "海岸", "森林")
MULT <- list(rep(1, N), s$consol30, s$coast, s$forest)
for (ti in seq_along(TAGS)) for (bi in seq_along(BINS))
  set(s, j = paste0("N", TAGS[ti], "_", BLAB[bi]),
      value = s[[BINS[bi]]] * MULT[[ti]])

gap <- abs(rowSums(s[, ..BINS]) - s$obs_n_days)
cat(sprintf("\n検算1 sum_b n_b = n_days: 最大差 %.3e（%d 行すべてで < 1e-9: %s）\n",
            max(gap), N, all(gap < 1e-9)))
stopifnot(max(gap) < 1e-8)

cat("\nビンごとの滞在時間（日）\n")
bs <- rbindlist(lapply(seq_along(BINS), function(i) data.table(
  bin = BLAB[i], 平均 = mean(s[[BINS[i]]]), ゼロ率 = mean(s[[BINS[i]]] == 0),
  最大 = max(s[[BINS[i]]]), 高温側 = BLAB[i] %in% HOT, 参照 = BLAB[i] == REF)))
print(bs[, .(bin, 平均 = round(平均, 3), ゼロ率 = sprintf("%.1f%%", 100 * ゼロ率),
             最大 = round(最大, 2), 高温側, 参照)], row.names = FALSE)

# =============================================================================
# 2. 設計の階数 —— 「総日数を増やす」向きは零空間にある
# =============================================================================
cat("\n", strrep("=", 78), "\n2. 検算2 設計の階数（本体の根拠）\n",
    strrep("=", 78), "\n", sep = "")
fe <- s[, .(city_id, year)]
nd <- as.matrix(demean(s[, .(obs_n_days)], fe, tol = 1e-10, iter = 10000))
ndc <- s[, .(k = uniqueN(obs_n_days)), by = city_id]
cat(sprintf("n_days: 相異値 %d 個（%s）、FE 除去後の sd = %.3e\n",
            uniqueN(s$obs_n_days),
            paste(sort(unique(s$obs_n_days)), collapse = "/"), sd(nd)))
cat(sprintf("  市町村内で値が2個以上ある市町村: %d / %d\n", sum(ndc$k > 1), nrow(ndc)))
stopifnot(sd(nd) < 1e-9, all(ndc$k == 1L))
cat("  → **n_days は市町村内で一定なので、市町村FE 単独で吸収される。**\n")
cat("    **年FE は何も寄与していない。**（2026年12月13日の `/code-review` 所見6）\n")
cat("  → したがって総量方向が識別されないのは**滞在時間ビンのモデルの構造的性質では\n")
cat("    なく、窓の作り方（市町村ごとに固定長）の性質である。** 窓長が年で変われば\n")
cat("    総量方向は識別される。「構造的に組み替えのモデル」とは書かない。\n")

rk <- rbindlist(lapply(seq_along(TAGS), function(ti) {
  cols <- paste0("N", TAGS[ti], "_", BLAB)
  X <- as.matrix(demean(s[, ..cols], fe, tol = 1e-10, iter = 10000))
  res <- NA_real_
  if (ti == 1) {
    res <- max(abs(rowSums(X)))               # 主効果の和は 0 になるはず
  } else {
    Z <- as.matrix(demean(s[, ..lv], fe, tol = 1e-10, iter = 10000))
    res <- max(abs(qr.resid(qr(Z), rowSums(X))))   # 交差の和は lv に張られるはず
  }
  data.table(ブロック = TNAM[ti], 列 = ncol(X), 階数 = qr(X)$rank,
             和の残差 = res)
}))
cat("\nブロックごとの階数（FE 除去後）\n")
print(rk[, .(ブロック, 列, 階数, 和の残差 = sprintf("%.2e", 和の残差))], row.names = FALSE)
stopifnot(all(rk$階数 == length(BINS) - 1L), max(rk$和の残差) < 1e-9)
cat("\n  → **4ブロックすべてが1階数ずつ落ちる。**\n")
cat("    主効果: sum_b n_b = n_days が FE に吸収される → 和が厳密に 0\n")
cat("    交差  : sum_b (n_b * m_i) = n_days * m_i は「市町村の関数 ＋ m × 年」なので\n")
cat("            FE と水準飽和 lv に張られる（残差 1e-12 台）\n")
cat("  → **このモデルは構造的に『組み替え』のモデルである。**\n")
cat("    「総日数を増やす」向き（全1ベクトル）は**設計の零空間**に入るので、\n")
cat("    その θ は参照ビンの取り方だけで決まる ＝ **データは何も言っていない**。\n")

mkrhs <- function(ref) c(unlist(lapply(TAGS, function(t)
  paste0("N", t, "_", setdiff(BLAB, ref)))), lv, CTRL)
for (r in c(REF, REF2)) {
  X <- as.matrix(demean(s[, mkrhs(r), with = FALSE], fe, tol = 1e-10, iter = 10000))
  q <- qr(X)
  cat(sprintf("  参照を %-9s に取ると: 列 %d、階数 %d、pivot 恒等 %s\n",
              r, ncol(X), q$rank, identical(q$pivot, seq_len(ncol(X)))))
  stopifnot(q$rank == ncol(X), identical(q$pivot, seq_len(ncol(X))))
}
sv(rk, "rank")

# =============================================================================
# 3. 当てはめ
# =============================================================================
cat("\n", strrep("=", 78), "\n3. 当てはめ（参照 = ", REF, "）\n",
    strrep("=", 78), "\n", sep = "")
KB <- setdiff(BLAB, REF)
fit <- function(ref) {
  rhs <- mkrhs(ref)
  M <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                                paste(rhs, collapse = " + "))),
             s, cluster = ~city_id, fixef.rm = "none",
             ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE)
  allv <- unique(c("log_yield", rhs))
  MM <- as.matrix(demean(s[, ..allv], fe, tol = 1e-10, iter = 10000))
  Xt <- MM[, rhs, drop = FALSE]; Yt <- MM[, "log_yield"]
  q <- qr(Xt); kj <- ncol(Xt)
  stopifnot(q$rank == kj, identical(q$pivot, seq_len(kj)))
  bb <- qr.coef(q, Yt); ee <- qr.resid(q, Yt); Rinv <- chol2inv(qr.R(q))
  Sg <- rowsum(Xt * ee, as.integer(factor(s$city_id)))
  V <- (N - 1) / (N - kj - K_FE) * G / (G - 1) * Rinv %*% crossprod(Sg) %*% Rinv
  list(rhs = rhs, M = M, b = bb, V = V, k = kj)
}
P <- fit(REF)
cat(sprintf("係数 %d 本（ビン %d × 修飾 %d ＋ 水準飽和 %d ＋ 統制 %d）、FE %d\n",
            P$k, length(KB), length(TAGS), length(lv), length(CTRL), K_FE))
cat(sprintf("クラスター %d → **VCV の階数は高々 %d。全%d係数の同時検定は引けない**\n",
            G, G - 1L, P$k))
cat("  （方針文書 §5.2 が警告している制約。ブロック単位の検定は問題ない）\n")
cat(sprintf("\n検算2b 手組み 対 fixest: 係数 最大差 %.2e、se 最大差 %.2e\n",
            max(abs(P$b - coef(P$M)[P$rhs])),
            max(abs(sqrt(diag(P$V)) - se(P$M)[P$rhs]))))
stopifnot(max(abs(P$b - coef(P$M)[P$rhs])) < 1e-10,
          max(abs(sqrt(diag(P$V)) - se(P$M)[P$rhs])) < 1e-10)

cf <- P$b
sef <- setNames(sqrt(diag(P$V)), P$rhs)   # diag() は名前を落とす
ct <- rbindlist(lapply(KB, function(b) {
  nm <- function(t) paste0("N", t, "_", b)
  data.table(bin = b, 平均滞在 = mean(s[[paste0("obs_bin_", b)]]),
             主効果 = unname(cf[nm("")]),  主_t = unname(cf[nm("")] / sef[nm("")]),
             整備率 = unname(cf[nm("c")]), 整_t = unname(cf[nm("c")] / sef[nm("c")]),
             海岸 = unname(cf[nm("k")]),   森林 = unname(cf[nm("f")]))
}))
cat(sprintf("\nビンごとの係数（参照 %s からの入れ替え1日あたり。クラスター頑健）\n", REF))
print(ct[, .(bin, 平均滞在 = round(平均滞在, 2),
             主効果 = round(主効果, 6), 主_t = round(主_t, 2),
             整備率 = round(整備率, 6), 整_t = round(整_t, 2),
             海岸 = round(海岸, 6), 森林 = round(森林, 6))], row.names = FALSE)
cat("  **読み方: 「参照ビンから1日をこのビンへ移したときの対数収量の変化」。**\n")
cat("  水準そのものではない（水準は零空間なので識別されない）。\n")

# --- 検算3: HD35 は滞在時間ビンの張る空間に入らない ------------------------
rh <- qr.resid(qr(as.matrix(s[, ..BINS])), s$h)
cat(sprintf("\n検算3 HD35 をビンに回帰した残差: 最大 |e| = %.4f 日、R^2 = %.5f\n",
            max(abs(rh)), 1 - sum(rh^2) / sum((s$h - mean(s$h))^2)))
stopifnot(max(abs(rh)) > 0.1)
cat("  → **切れ目に 35 が無い（34_36 がまたぐ）ので HD35 は span に入らない。**\n")
cat("    恒等式はここでは閉じない ＝ 切れ目に 35 を持つ `obs_mb_*` が要る（T34b）。\n")
cat("    同時に**「HD35 を +3日」はビン空間で厳密には表せない**。以下は\n")
cat("    「34℃以上の滞在を +3日」で近似し、その近似自体を明示する。\n")

# =============================================================================
# 4. Q（評価分布）と向き
# =============================================================================
cat("\n", strrep("=", 78), "\n4. Q と「+3日」を与える向き\n", strrep("=", 78), "\n", sep = "")
hbar <- s[, .(m = mean(h)), by = gkey]
top5 <- hbar[order(-m)][seq_len(NTOP), sort(gkey)]
QS <- list(Q_hist = rep(TRUE, N), Q_2010 = s$gkey == "2010", Q_top5 = s$gkey %in% top5)
cat(sprintf("Q_top5 = %s（年平均 HD35 上位%d年）\n", paste(top5, collapse = ", "), NTOP))
for (nm in names(QS))
  cat(sprintf("  %-7s n = %4d、平均 HD35 = %.3f、34℃以上の滞在 = %.3f 日\n",
              nm, sum(QS[[nm]]), mean(s$h[QS[[nm]]]), mean(rowSums(s[QS[[nm]], ..HOTC]))))

QB <- sapply(QS, function(i) colMeans(s[i, ..BINS])); rownames(QB) <- BLAB
cat("\nQ ごとのビン平均滞在（日）\n")
print(data.table(bin = BLAB, Q_hist = round(QB[, "Q_hist"], 3),
                 Q_2010 = round(QB[, "Q_2010"], 3), Q_top5 = round(QB[, "Q_top5"], 3),
                 `2010-hist` = round(QB[, "Q_2010"] - QB[, "Q_hist"], 3)), row.names = FALSE)

mk <- function(to, from, lab, note) {
  dv <- setNames(numeric(length(BLAB)), BLAB); dv[to] <- dv[to] + DELTA
  if (!is.null(from)) dv[names(from)] <- dv[names(from)] - DELTA * from / sum(from)
  list(lab = lab, d = dv, note = note)
}
cool <- setdiff(BLAB, HOT)
w_hist <- QB[, "Q_hist"]
# 生の断面差は(a)総量成分を含み(b)**標本構成と交絡する**（2010年は 196/209 市町村
# しか居ない）。(a) は零空間なので射影して落とす。(b) は市町村内差で取り直して比べる。
# 2026年12月13日の `/code-review` 所見4・5。
dw_raw <- QB[, "Q_2010"] - QB[, "Q_hist"]
nd10 <- mean(s$obs_n_days[QS$Q_2010]) - mean(s$obs_n_days[QS$Q_hist])
cat(sprintf("\n標本内の温暖化の向き（生の断面差）: 合計 %+.5f 日 = 平均 n_days の差 %+.5f\n",
            sum(dw_raw), nd10))
stopifnot(abs(sum(dw_raw) - nd10) < 1e-9)
cat("  **n_days は市町村内で一定なので、この差は『2010年の登熟期間が長い』ではなく\n")
cat("  まるごと標本構成である**（2010年に居るのは 196/209 市町村。所見4）。\n")
# (b) 市町村内で取り直した温暖化の向き: 各市町村の2010年 − その市町村自身の平均
c10 <- unique(s$city_id[QS$Q_2010])
sw  <- s[city_id %in% c10]
mb  <- sw[, lapply(.SD, mean), by = city_id, .SDcols = BINS]
m10 <- sw[gkey == "2010", c("city_id", BINS), with = FALSE]
setnames(mb, BINS, paste0("mu_", BLAB))
jj <- merge(m10, mb, by = "city_id", all.x = TRUE)
stopifnot(nrow(jj) == nrow(m10), !anyNA(jj))
dw_win <- setNames(
  colMeans(as.matrix(jj[, ..BINS]) - as.matrix(jj[, paste0("mu_", BLAB), with = FALSE])),
  BLAB)
cat(sprintf("  市町村内で取り直すと      : 合計 %+.5f 日（構成が落ちる）\n", sum(dw_win)))
cat(sprintf("  生の断面差との相関        : %.4f\n", cor(dw_raw, dw_win)))
mk6 <- function(v) { v2 <- v - sum(v) / length(v); v2 * (DELTA / sum(v2[HOT])) }
dw6  <- mk6(dw_raw)          # D6  : 生の断面差 → 射影 → 規格化
dw6w <- mk6(dw_win)          # D6w : 市町村内差 → 射影 → 規格化
cat(sprintf("  射影で落とした総量成分は 3日 のうち %.4f 日 ＝ %.2f%%\n",
            abs(sum(dw_raw)) * (DELTA / sum((dw_raw - sum(dw_raw) / length(dw_raw))[HOT])),
            100 * abs(sum(dw_raw)) * (DELTA / sum((dw_raw - sum(dw_raw) / length(dw_raw))[HOT])) / DELTA))
cat("  **小さいが原理的に識別されないので落とす。**\n")
DIRS <- list(
  mk("34_36", setNames(1, "22_24"),  "D1 最頻ビンから",   "22_24（最頻）が3日手放す"),
  mk("34_36", setNames(1, "32_34"),  "D2 隣のビンから",   "32_34（隣）が3日手放す"),
  mk("34_36", setNames(1, "16_18"),  "D3 涼しいビンから", "16_18 が3日手放す"),
  mk("34_36", w_hist[cool],          "D4 全体から按分",   "34未満すべてが Q_hist の比で手放す"),
  mk("38plus", setNames(1, "22_24"), "D5 極端な側へ",     "行き先を 38plus にする"),
  list(lab = "D6 標本内の温暖化", d = dw6,
       note = "Q_2010 − Q_hist（生の断面差）を射影・規格化。**標本構成と交絡**"),
  list(lab = "D6w 市町村内の温暖化", d = dw6w,
       note = "各市町村の2010年 − 自身の平均。**構成を落とした版**（所見5）"),
  list(lab = "D0 総量を増やす", d = { v <- setNames(numeric(length(BLAB)), BLAB)
       v["34_36"] <- DELTA; v }, note = "3日を足すだけ（**零空間 ＝ 識別されない**）")
)
# 支持の診断は2本要る。手放す側と受け取る側で別の壊れ方をするため。
#   実行率: 手放す側に、求められた質量のうちどれだけが実際にあるか（0〜1）。
#           全か無かにすると D6 の 0.0099 日という微小成分が制約になるので連続量。
#   外挿度: 受け取る側の**各ビンごと**に（入れる質量 ÷ そのビンの平均滞在時間）を
#           取り、その**最大**。支持の外へどれだけ出るか。D5 の壊れ方はこちらにしか
#           出ない。**集計（合計÷合計）にすると薄められる** —— D6 のように厚いビン
#           （24_26 の 8.4 日など）にも少し配ると分母が膨らみ、34_36 への 2.49 日
#           （平均 1.01 日 ＝ 2.5倍）が 0.3 倍に見えてしまう。
#           2026年12月13日の `/code-review` 所見3。
feas <- function(dv, qi) {
  neg <- dv[dv < -1e-12]
  if (!length(neg)) return(NA_real_)
  M <- as.matrix(s[qi, paste0("obs_bin_", names(neg)), with = FALSE])
  need <- -neg
  mean(rowSums(pmin(M, rep(need, each = nrow(M)))) / sum(need))
}
extrap <- function(dv, qi) {
  pos <- dv[dv > 1e-12]
  if (!length(pos)) return(NA_real_)
  max(pos / colMeans(s[qi, paste0("obs_bin_", names(pos)), with = FALSE]))
}
dtab <- rbindlist(lapply(DIRS, function(z) as.data.table(c(
  list(向き = z$lab, 合計 = sum(z$d), 高温側 = sum(z$d[HOT]),
       保存 = abs(sum(z$d)) < 1e-9, 実行率 = feas(z$d, QS$Q_hist),
       外挿度 = extrap(z$d, QS$Q_hist)),
  as.list(round(z$d, 4))))))
cat("\n向きベクトル d_b（日）。「合計」が 0 なら質量保存\n")
print(dtab[, .(向き, 合計 = round(合計, 6), 高温側 = round(高温側, 3), 保存,
               実行率 = fifelse(is.na(実行率), "—", sprintf("%.1f%%", 100 * 実行率)),
               外挿度 = sprintf("%.1f倍", 外挿度),
               `16_18` = `16_18`, `22_24` = `22_24`, `32_34` = `32_34`,
               `34_36` = `34_36`, `38plus` = `38plus`)], row.names = FALSE)
cat("「実行率」= 手放す側に実際にある質量 ÷ 求められた質量（Q_hist 上の平均）\n")
cat("「外挿度」= 受け取る側へ入れる質量 ÷ そのビンの平均滞在時間\n")
for (z in DIRS) cat(sprintf("  %-18s %s\n", z$lab, z$note))

# =============================================================================
# 5. theta_Q
# =============================================================================
cat("\n", strrep("=", 78), "\n5. theta_Q —— 同じ「+3日」でも向きで割れる\n",
    strrep("=", 78), "\n", sep = "")
# 質量保存なら d_ref = -sum_{b != ref} d_b なので、参照を落とした係数に
# そのまま d_b を載せれば θ は参照の取り方に依らない（検算4 で確認）。
avec <- function(dv, qi, rhs, ref) {
  a <- setNames(numeric(length(rhs)), rhs)
  mm <- c(1, mean(s$consol30[qi]), mean(s$coast[qi]), mean(s$forest[qi]))
  kb <- setdiff(BLAB, ref)
  for (ti in seq_along(TAGS)) a[paste0("N", TAGS[ti], "_", kb)] <- dv[kb] * mm[ti]
  a
}
TH <- rbindlist(lapply(names(QS), function(qn) rbindlist(lapply(DIRS, function(z) {
  a <- avec(z$d, QS[[qn]], P$rhs, REF)
  th <- sum(a * cf); v <- as.numeric(t(a) %*% P$V %*% a)
  data.table(Q = qn, 向き = z$lab, 保存 = abs(sum(z$d)) < 1e-9,
             theta = th, se = sqrt(v), t = th / sqrt(v),
             lo = th - 1.96 * sqrt(v), hi = th + 1.96 * sqrt(v))
}))))
cat("theta_Q（対数収量の変化。％表示）\n")
print(TH[, .(Q, 向き, 保存, theta = pct(theta), se = pct(se), t = round(t, 2),
             CI = sprintf("[%s, %s]", pct(lo), pct(hi)))], row.names = FALSE)
cat("\n**D0 の行は参照ビンの取り方だけで決まる（検算4）。数値として読んではいけない。**\n")

# 絞り込みの規則は**外挿度 < 10 倍の1本だけ**にする。桁違いの外挿を読まないという
# 規則は結果を見る前に言えるからである。実行率は**列として報告するが絞り込みには
# 使わない** —— 閾値を結果を見てから選べてしまい、研究者の自由度になるため。
# （実行率 90%% で切ると、外挿度が最小 0.3 倍の D6 —— 事前登録済みで最も支持されて
#  いる向き —— が落ちて幅が 0.123%% に見える。それは絞り込みの作為である。）
FEAS <- dtab[保存 == TRUE & 外挿度 < 10]$向き
cat(sprintf("\n外挿度 < 10 倍の保存の向き: %s\n", paste(FEAS, collapse = "、")))
cat("  **D5 だけが落ちる** —— 行き先の 38plus は平均 0.008 日・95.3% がゼロで、\n")
cat("  3 日入れるのは平均の 365 倍。実際 se は他の11倍（±5.1%）で、点推定は読めない。\n")
cat("  実行率は参考列。D2・D3 は手放す側に 3 日が無い（32_34 は平均 2.63 日、\n")
cat("  16_18 は 1.84 日）ので、θ 自体も外挿を含む。\n")
cat("  **D1〜D4 と D6 の外挿度は 2.9〜3.0 倍でほぼ並ぶ** —— 集計版では D6 が 0.3 倍と\n")
cat("  出ていたが、それは厚いビンにも少し配ったことで分母が膨らんだ人工物だった\n")
cat("  （所見3）。**「D6 だけが支持の内側」とは書かない。**\n")
cat("\n質量保存の向きの中での幅\n")
for (qn in names(QS)) {
  g <- TH[Q == qn & 保存 == TRUE]; gf <- g[向き %in% FEAS]
  d6 <- g[向き == "D6 標本内の温暖化"]
  cat(sprintf("  %-7s 全体 %s 〜 %s（幅 %s）／ 外挿度<10 %s 〜 %s（**幅 %s**）／ D6 単独 %s\n",
              qn, pct(min(g$theta)), pct(max(g$theta)), pct(max(g$theta) - min(g$theta)),
              pct(min(gf$theta)), pct(max(gf$theta)),
              pct(max(gf$theta) - min(gf$theta)), pct(d6$theta)))
}
a16 <- avec(Filter(function(w) w$lab == "D1 最頻ビンから", DIRS)[[1]]$d, QS$Q_hist, P$rhs, REF) -
       avec(Filter(function(w) w$lab == "D6 標本内の温暖化", DIRS)[[1]]$d, QS$Q_hist, P$rhs, REF)
d16 <- sum(a16 * cf); s16 <- sqrt(as.numeric(t(a16) %*% P$V %*% a16))
cat(sprintf("\n**素朴な「最頻ビンから3日」（D1 %s、t %.2f）に対し、標本内で実際に起きた\n",
            pct(TH[Q == "Q_hist" & 向き == "D1 最頻ビンから"]$theta),
            TH[Q == "Q_hist" & 向き == "D1 最頻ビンから"]$t))
cat(sprintf("  温暖化の向き（D6）は %s（t %.2f）で、差 %s は p = %.4f で有意。**\n",
            pct(TH[Q == "Q_hist" & 向き == "D6 標本内の温暖化"]$theta),
            TH[Q == "Q_hist" & 向き == "D6 標本内の温暖化"]$t,
            pct(d16), 2 * pnorm(-abs(d16 / s16))))
cat("  **「高温日が +3日」型のシナリオは、実際の温暖化パターンより害を大きく見せる。**\n")

# --- 機構 -------------------------------------------------------------------
# **ビン別の寄与 d_b * beta_b は参照に依存するので機構として読めない。**
# 不変なのは (i) 和 sum_b d_b beta_b と (ii) **対の差 beta_j - beta_i** だけである。
# 参照を below_12 に替えると D1 の −1.693% は丸ごと 34_36 の流入から 22_24 の流出へ
# 移る（+0.138% と −1.831%）。2026年12月13日の `/code-review` 所見2。
cat("\n機構: **不変な量だけで言う**（対の差。1日あたり％。参照に依らない）\n")
prs <- list(c("34_36", "22_24"), c("32_34", "22_24"), c("32_34", "34_36"),
            c("36_38", "34_36"), c("30_32", "22_24"))
bb <- setNames(numeric(length(BLAB)), BLAB); bb[KB] <- cf[paste0("N_", KB)]
pr <- rbindlist(lapply(prs, function(z) data.table(
  移送 = sprintf("%s → %s", z[2], z[1]), 率 = bb[z[1]] - bb[z[2]])))
print(pr[, .(移送, `1日あたり` = pct(率, 4))], row.names = FALSE)
cat("  D1 は 22_24 → 34_36 の**単一移送**なので、主効果の寄与はこの表だけで尽きる:\n")
cat(sprintf("    3 日 × %s = %s（検算: 主効果計と一致）\n",
            pct(bb["34_36"] - bb["22_24"], 4), pct(3 * (bb["34_36"] - bb["22_24"]))))
cat(sprintf("  **1日を 34_36 ではなく 32_34 に落とすと %s 得する。**\n",
            pct(bb["32_34"] - bb["34_36"], 4)))
cat("  D6 は高温側 3 日のうち 34_36 に 2.49 日しか置かず、32_34 に 3.04 日を置く。\n")
cat("  **行き先の構成が違うことが D1 との差の源である。**\n")
# 参照に依存する分解は、参照を明記したうえで**帳簿として**だけ出す
dcm <- rbindlist(lapply(DIRS, function(z) data.table(
  参照 = REF, 向き = z$lab, bin = BLAB, d = z$d, 係数 = bb, 寄与 = z$d * bb)))
mo <- dcm[, .(主効果計 = sum(寄与)), by = 向き]
mo[, theta := TH[Q == "Q_hist"][match(mo$向き, 向き)]$theta]
mo[, 修飾項の寄与 := theta - 主効果計]
cat("\n主効果計と修飾項の寄与（**和は参照に不変**。Q_hist）\n")
print(mo[, .(向き, 主効果計 = pct(主効果計), theta = pct(theta),
             修飾項の寄与 = pct(修飾項の寄与))], row.names = FALSE)
cat("  t34a_decomp.csv のビン別「寄与」列は**参照 ", REF, " の下での帳簿**であって、\n", sep = "")
cat("  機構ではない（参照を替えると別の配分になる）。参照は CSV の列に入れてある。\n")
sv(dcm, "decomp")

cat("\n向きの差（Q_hist。質量保存どうし。同じ VCV なので (a1-a2)'V(a1-a2)）\n")
cons <- Filter(function(z) abs(sum(z$d)) < 1e-9, DIRS)
dif <- rbindlist(lapply(seq_along(cons), function(i) rbindlist(lapply(
  seq_along(cons), function(j) if (i >= j) NULL else {
    a <- avec(cons[[i]]$d, QS$Q_hist, P$rhs, REF) -
         avec(cons[[j]]$d, QS$Q_hist, P$rhs, REF)
    dd <- sum(a * cf); v2 <- as.numeric(t(a) %*% P$V %*% a)
    data.table(A = cons[[i]]$lab, B = cons[[j]]$lab, 差 = dd, se = sqrt(v2),
               t = dd / sqrt(v2), p = 2 * pnorm(-abs(dd / sqrt(v2))))
  }))))
print(dif[, .(A, B, 差 = pct(差), t = round(t, 2), p = signif(p, 3))], row.names = FALSE)
cat(sprintf("\n**%d 組中 %d 組で p < 0.05**\n", nrow(dif), sum(dif$p < 0.05)))

# =============================================================================
# 6. 検算4 参照ビンの取り方に依らないこと（別の参照で当てはめ直す）
# =============================================================================
cat("\n", strrep("=", 78), "\n6. 検算4 参照ビンの取り方（", REF, " 対 ", REF2, "）\n",
    strrep("=", 78), "\n", sep = "")
P2 <- fit(REF2)
# 射影**前**の D6 も入れる（所見7。§0.5 の 5.5e-05 を再現可能にする）
dw6u <- dw_raw * (DELTA / sum(dw_raw[HOT]))
INVD <- c(DIRS, list(list(lab = "D6 射影前（参考）", d = dw6u,
                          note = "質量保存でない。識別されないことの実演")))
inv <- rbindlist(lapply(INVD, function(z) {
  a1 <- avec(z$d, QS$Q_hist, P$rhs,  REF)
  a2 <- avec(z$d, QS$Q_hist, P2$rhs, REF2)
  data.table(向き = z$lab, 保存 = abs(sum(z$d)) < 1e-9,
             参照1 = sum(a1 * P$b), 参照2 = sum(a2 * P2$b))
}))
inv[, 差 := 参照2 - 参照1]
print(inv[, .(向き, 保存, 参照1 = pct(参照1), 参照2 = pct(参照2),
              差 = sprintf("%+.3e", 差))], row.names = FALSE)
stopifnot(max(abs(inv[保存 == TRUE]$差)) < 1e-10,
          all(abs(inv[保存 == FALSE]$差) > 1e-8))
cat("\n  → **質量保存の向きは参照に依らない**（sum_b d_b = 0 なので正規化が落ちる）。\n")
cat("    **D0 だけ動く** ＝ 「総日数を3日増やす」は正規化の選択そのものであり、\n")
cat("    **データからは何も出ていない**。\n")

# =============================================================================
# 7. T23 の4形との比較 —— 向きの幅は関数形の幅より大きいか
# =============================================================================
cat("\n", strrep("=", 78), "\n7. T23 の4形との比較（Delta = ", DELTA, "、Q_hist）\n",
    strrep("=", 78), "\n", sep = "")
t23f <- file.path(OUT, "t23_theta.csv")
cmp <- NULL
if (!file.exists(t23f)) {
  cat("**t23_theta.csv が無いので比較は飛ばす**（t23_scenario_target.R を先に回す）\n")
} else {
  t23 <- fread(t23f, encoding = "UTF-8")[Q == "Q_hist" & Delta == DELTA]
  stopifnot(nrow(t23) == 4L)
  g  <- TH[Q == "Q_hist" & 保存 == TRUE]
  gf <- g[向き %in% FEAS]
  cmp <- rbind(
    t23[, .(出所 = "T23 関数形", 名 = spec, theta, se, t)],
    g[,   .(出所 = "T34a 向き",  名 = 向き,  theta, se, t)])
  print(cmp[, .(出所, 名, theta = pct(theta), se = pct(se), t = round(t, 2))],
        row.names = FALSE)
  w23 <- max(t23$theta) - min(t23$theta)
  wdir <- max(gf$theta) - min(gf$theta)
  cat(sprintf("\n関数形の幅（T23 の4形）    : %s 〜 %s → **%s**\n",
              pct(min(t23$theta)), pct(max(t23$theta)), pct(w23)))
  cat(sprintf("向きの幅（外挿度<10）      : %s 〜 %s → **%s**\n",
              pct(min(gf$theta)), pct(max(gf$theta)), pct(wdir)))
  cat(sprintf("\n額面どおりに並べると %.1f 倍。**しかしこれは誇張である。**\n", wdir / w23))
  # **摂動が違う。** T23 の Delta=3 は HD35（日数）を +3日、T34a は 34℃以上の滞在を
  # +3日。基準値が 3.087 日 対 1.197 日 なので、相対的な摂動は T34a の方が大きい。
  # theta は向きのスケールに**厳密に線形**なので、換算は近似ではない。
  # 2026年12月13日の `/code-review` 所見1。
  bh <- mean(s$h); bhot <- mean(rowSums(s[, ..HOTC]))
  rr <- (DELTA / bhot) / (DELTA / bh)
  cat(sprintf("  T23 の摂動 : HD35 を +%d 日（平均 %.3f 日 → 基準比 %+.1f%%）\n",
              DELTA, bh, 100 * DELTA / bh))
  cat(sprintf("  T34a の摂動: 34℃以上の滞在を +%d 日（平均 %.3f 日 → 基準比 %+.1f%%）\n",
              DELTA, bhot, 100 * DELTA / bhot))
  cat(sprintf("  **相対的な摂動は T34a の方が %.2f 倍大きい。**\n", rr))
  cat(sprintf("  θ は向きのスケールに厳密に線形なので、そろえると幅は %s → **%s**、\n",
              pct(wdir), pct(wdir / rr)))
  cat(sprintf("  比は **%.1f 倍** になる。\n", (wdir / rr) / w23))
  cat("  → **どちらの読み方でも「向き > 関数形」は保つが、倍率は 7.5 と 2.9 で違う。\n")
  cat("    両方を書く。「同じ土俵」とは書かない。**\n")
  cat("    （額面の 7.5 倍は「報告されてきた『+3日』を額面どおり読んだとき」の比で、\n")
  cat("     2.9 倍は「気候変化の大きさをそろえたとき」の比である。）\n")
  bin23 <- t23[spec %like% "用量ビン"]$theta
  pool23 <- t23[spec %like% "線形プール"]$theta
  stopifnot(length(bin23) == 1L, length(pool23) == 1L)   # 所見10: ラベル変更で黙らない
  d6t <- g[向き == "D6 標本内の温暖化"]$theta
  cat(sprintf("\nT23 の (3a) 用量ビン %s と T34a の D6 %s は額面では近いが、\n",
              pct(bin23), pct(d6t)))
  cat(sprintf("  スケールをそろえると D6 は %s なので、**「近い」とは書かない**（所見1）。\n",
              pct(d6t / rr)))
  cat(sprintf("  言えるのは**どちらも素朴な線形プール（%s）より害を小さく出す**ことだけ。\n",
              pct(pool23)))
  sv(cmp, "compare")
}

# =============================================================================
# 8. 出力
# =============================================================================
cat("\n", strrep("=", 78), "\n8. 出力\n", strrep("=", 78), "\n", sep = "")
sv(bs, "bins"); sv(ct, "coef"); sv(TH, "theta"); sv(dtab, "direction")
sv(inv, "invariance")
OUTS <- c("t34a_bins", "t34a_coef", "t34a_theta", "t34a_direction",
          "t34a_invariance", "t34a_rank", "t34a_decomp")
if (!is.null(cmp)) OUTS <- c(OUTS, "t34a_compare")
have <- sort(sub("\\.csv$", "", grep("^t34a_.*\\.csv$", list.files(OUT), value = TRUE)))
miss <- setdiff(OUTS, have); extra <- setdiff(have, OUTS)
cat(sprintf("一覧 %d 本: %s\n", length(OUTS), paste(sort(OUTS), collapse = ", ")))
if (!length(miss) && !length(extra)) cat("一覧と実際の出力が一致\n") else {
  if (length(miss))  cat(sprintf("**不一致: 出ていない: %s**\n", paste(miss, collapse = ", ")))
  if (length(extra)) cat(sprintf("**不一致: 一覧に無い: %s**\n", paste(extra, collapse = ", ")))
}
fin()
