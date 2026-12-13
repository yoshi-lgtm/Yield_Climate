# =============================================================================
# T34b: 日数ビン軸で恒等式を閉じる（方針文書 261206 §5.1 第1段b・§5.2）
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t34b_daycount_bins.R
#
# 出力 : research/model/output/t34b_{bins,rank,coef,ladder,transfer,direction,
#        theta,mitigation,restrict,trim,loo,invariance,compare}.csv と t34b_log.txt
#        （13本。実際の出力との突合は §12）
#
# -----------------------------------------------------------------------------
# T34a との違いはただ1つ：**切れ目に 35 がある**
#
#   log y_it = a_i + t_t + sum_b [beta_b + delta_b c_i + gamma_b coast_i
#                                 + eta_b forest_i] m_itb + X' theta + e_it
#
#   m_itb = obs_mb_b = sum_d 1[TMP_max_d in [e_b, e_{b+1})] は**その階級に日最高気温が
#   入った日数**。S3 が 33・34・35 を切れ目に入れて作った（261212_s3_exposure_rebuild
#   §0.4・§1.1）。したがって
#
#       HD35 = sum_{b>=35} m_b,  HD34 = sum_{b>=34} m_b,  HD33 = sum_{b>=33} m_b
#
#   が**整数で厳密に**成り立つ（検算1。最大差 0）。T34a の滞在時間ビンでは 35 が
#   切れ目でないので HD35 は span に入らず、残差 4.47 日・R^2 0.962 だった（検算4 で
#   対比する）。**恒等式の第4軸（気温ビン軸）がここで開く。**
#
# -----------------------------------------------------------------------------
# 本体：報告されてきた「整備率の緩和効果」のうち、HD35 が見ていない部分
#
#   HD35 を使う報告式は、飽和モデルの重み関数に
#       delta_b = delta * 1[b >= 35]
#   という制約を置いている ＝ **35℃未満の日には緩和効果の重みをゼロで与える**。
#   日数ビン軸ではこの制約が**明示的な線形制約**になるので検定できる（§9）。
#
#   **結果：4ブロックすべてで額面上は棄却される**（主効果 F 5.18 p 1.0e-08、整備率
#   F 6.56 p 2.0e-11、海岸 p 2.4e-15、森林 p 2.1e-05。df2 = G-1 = 208）。
#   **内訳を取ると棄却はまるごと「35℃未満は参照と同じ」の側から来ている** ——
#   「35以上の3ビンは互いに等しい」の方は主効果 p 0.285・整備率 p 0.343 で
#   棄却されない。
#
#   **ただし2つのブロックで頑健性が分かれる（検算9）。** 35℃未満には
#   `14_16`（ゼロ率 93.5%・平均 0.22日）のような疎なビンが混ざっている。
#
#     - **主効果（収量の応答）の棄却は頑健** —— 35未満をゼロ率 50% 以下の
#       **8本**に絞っても p 4.0e-06（制約 10本）、**5本**（20% 以下）でも p 8.5e-06
#       （制約 7本）。**「本」はビンの数、「制約」はそれに 35以上の等値制約2本を
#       足した数である。
#     - **整備率（緩和）の棄却は頑健でない** —— 同じ trim で p 2.0e-11 → 0.013
#       → 0.113。**`14_16` 1本を落とすだけで 0.0042 に動く**（その係数は t −5.58
#       だが非ゼロの回帰子は全体の 6.5% にしかない）。
#
#   > **収量の応答について：HD35 の誤りは 35〜36・36〜38・38以上 をひとまとめに
#   > したことではない。35℃未満の日に重みゼロを与えたことである。**
#   > **緩和（整備率）については棄却を主張しない。**
#
#   これが方針文書 §5.2 の言う「名前の付いた汚染項」の、実際に取れた形である。
#
# -----------------------------------------------------------------------------
# **「報告値のうち X% は 35℃未満の日に帰属する」とは書けない**（§8）
#
#   方針文書 §5.2 はその形を見込んでいたが、**その X% は識別されない。**
#   ビン別の寄与 d_b * delta_b は**参照ビンの取り方に依存する**（T34a の
#   `/code-review` 所見2 と同じ罠）。sum_b d_b = 0 でも部分和 sum_{b<35} d_b は
#   一般にゼロでないので、分子と分母に分けた時点で不変でなくなる。評価分布 Q
#   そのものを重みに取っても sum_b Q_b = n_days != 0 なので同じく不変でない。
#   **不変なのは「飽和モデルの答え」と「HD35 が与える答え」の差**だけである。
#   両者は別のモデルなので、差の分散には**2つのモデルの影響関数を積み上げた
#   同時クラスター VCV** を使う（§8 冒頭）。
#
#   **そしてその差は、どの向きでも有意にならない**（p 0.14〜0.91）。
#   飽和モデルのビン別 delta_b は個別には精度が足りない。**同時検定（§9）が
#   棄却するのと矛盾しない** —— 同時検定は個別の対比に無い検出力を持つ。
#   → **言えるのは「重み関数は棄却される」までで、「何割を取り逃している」は
#     言えない。** これは T34a の「+3日 は識別されない」と同族の否定的結果である。
#
# -----------------------------------------------------------------------------
# 閾値ダイヤルは名前の付いた移送率になる（§5）
#
#   35/34/33 で delta-hat が **4.36倍**動く（既報の「4.4倍」を本標本で再現）。
#   飽和モデルでは、この選択が**ビン間の移送率**（参照の取り方に依らない不変量）
#   に変わる。**検算8：HD35 のプール delta-hat は既報値 +0.00158047567
#   （S3 §0.6 の端から端までの検査）と一致する。**
#
# -----------------------------------------------------------------------------
# T34a の結論はここでも生きる（そして原因が切り分けられる）
#
#   sum_b m_b = n_days は**市町村内で一定**なので市町村FE 単独で吸収され、FE 除去後
#   のビン17本は和がゼロになる ＝ **4ブロックすべてが1階数ずつ落ちる**（検算2）。
#   「総日数を増やす」向きは**設計の零空間**にあり、識別されるのは質量保存の
#   組み替えだけである。**T34a と同じ結論だが、原因が違うことが分かる** ——
#   T34a では「35 が切れ目にない」という格子の問題も重なっていた。T34b ではその
#   問題が無い（検算4 で残差 0）のに**非識別は残る**。
#   → **非識別の原因は格子ではなく窓の作り方（市町村ごとに固定長）である。**
#
# -----------------------------------------------------------------------------
# T23 との比較：摂動は厳密に一致する。そして **T34a の倍率は再現しない**
#
#   T34a の「7.5倍（スケール調整 2.9倍）」は摂動の大きさが違うものの比較だった
#   （34℃以上の滞在 +3日 対 HD35 +3日。所見1）。T34b では恒等式が閉じるので
#   **向きを「HD35 がちょうど +3日 増える」ように取れる** ＝ T23 の Delta=3 と
#   **同一の摂動**で、換算が要らない。
#
#   **結果は 0.9 倍だった。**「HD35 が +3日」と報告される向きの幅は 0.304pp で、
#   T23 の関数形の幅 0.350pp と**ほぼ同じ（わずかに小さい）**。
#
#   > **「向きの自由度は関数形の自由度より大きい」という T34a の結論は、
#   > 軸を替えると成り立たない。** 日数ビン軸では同程度である。
#
#   ただし**これは「HD35 が +3日 と報告する向き」だけに絞った幅**である。
#   識別される質量保存の向き全体（D3・D4 を含む）では **0.622pp = 1.8倍** に広がり、
#   **その D3・D4 を HD35 は「変化なし」と採点する**。したがって本当の問題は幅の
#   倍率ではなく、**指標が見えない向きがあること**の方である（§7・§8）。
# =============================================================================

suppressMessages({ library(data.table); library(fixest) })
options(width = 200, datatable.print.nrows = 100)
setFixest_notes(FALSE)

pk <- function(x) x[file.exists(x)][1]
PANEL <- pk(c("research/model/kanto_panel_2000_2023.csv",
              "Yield_Climate/research/model/kanto_panel_2000_2023.csv"))
CD <- pk(c("results/city_coastdist.csv", "Yield_Climate/results/city_coastdist.csv"))
FR <- pk(c("results/city_forest.csv",    "Yield_Climate/results/city_forest.csv"))
stopifnot(!is.na(PANEL), !is.na(CD), !is.na(FR))
OUT <- file.path(dirname(PANEL), "output")
dir.create(OUT, showWarnings = FALSE)

con <- file(file.path(OUT, "t34b_log.txt"), open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)
# トップレベルの on.exit は発火しない（T34a の `/code-review` 所見9）
fin <- function() { try(sink(), silent = TRUE); try(close(con), silent = TRUE) }
options(error = function() { fin(); quit(status = 1L, save = "no") })

# --------------------------- 事前に固定する ---------------------------------
CTRL  <- c("GSR_78", "APCP_78")
DELTA <- 3                      # 「HD35 を +3日」。T23 と同じ本番値
NTOP  <- 5                      # Q_top5 の本数（T21・T23・T34a と同じ）
# S3 の DAY_BIN_EDGES = [12,14,...,30,32,33,34,35,36,38]
MB <- c("obs_mb_below_12", sprintf("obs_mb_%d_%d", seq(12, 30, 2), seq(14, 32, 2)),
        "obs_mb_32_33", "obs_mb_33_34", "obs_mb_34_35", "obs_mb_35_36",
        "obs_mb_36_38", "obs_mb_38plus")
MBNAN <- "obs_mb_nan"           # 窓内の TMP_max 欠測。S3 で合計 0日（検算1 で確認）
MBL <- sub("^obs_mb_", "", MB)
HI35 <- c("35_36", "36_38", "38plus")           # HD35 の台
HI34 <- c("34_35", HI35)
HI33 <- c("33_34", HI34)
LADD <- list(HD35 = HI35, HD34 = HI34, HD33 = HI33)
REF  <- "30_32"      # 参照ビン（最頻、9.1日）。**35℃未満に取る**（§9 の制約を
                     # 「35未満は 0、35以上は共通」と書けるようにするため）
REF2 <- "below_12"   # 参照の取り方に依らないことの確認用

sv <- function(x, nm) {
  p <- file.path(OUT, paste0("t34b_", nm, ".csv")); fwrite(x, p, bom = TRUE)
  cat(sprintf("  書き出し: %s\n", basename(p)))
}
pct <- function(x, k = 3) sprintf(paste0("%+.", k, "f%%"), 100 * x)

# =============================================================================
# 1. 標本と検算1 —— 恒等式が3段すべてで閉じる
# =============================================================================
cat(strrep("=", 78), "\n1. 標本と検算1（恒等式）\n", strrep("=", 78), "\n", sep = "")
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CD, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d <- merge(d, fread(FR, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")
# T23 と同一の標準化（市町村水準）。**coast/forest の尺度は beta・delta を変えない**
# （定数倍は設計の span を変えないため）が、T23 の数値と突き合わせるので揃えておく。
cs <- unique(d[, .(city_id, coast, forest)])
for (v in c("coast", "forest")) {
  mu <- mean(cs[[v]]); sg <- sd(cs[[v]]); set(d, j = v, value = (d[[v]] - mu) / sg)
}
vv <- c("log_yield", "obs_HD35", "obs_HD34", "obs_HD33", "obs_n_days", MB, MBNAN,
        "consol30", "coast", "forest", CTRL, "city_id", "year")
s <- d[complete.cases(d[, ..vv]), ..vv]
s[, gkey := as.character(year)]
keys <- sort(unique(s$gkey)); K <- length(keys)
N <- nrow(s); G <- uniqueN(s$city_id); K_FE <- G + K - 1
cl <- as.integer(factor(s$city_id))
fe <- s[, .(city_id, year)]
cat(sprintf("分析標本: %d 行 / %d 市町村 / %d 年\n", N, G, K))

cat(sprintf("\n%s: 合計 %.0f 日（窓内に TMP_max の欠測は無い）→ 設計から落とす\n",
            MBNAN, sum(s[[MBNAN]])))
stopifnot(all(s[[MBNAN]] == 0))

idt <- rbindlist(c(
  list(data.table(恒等式 = "sum_all m_b = n_days", 列 = length(MB),
                  最大差 = max(abs(rowSums(s[, ..MB]) - s$obs_n_days)))),
  lapply(names(LADD), function(nm) {
    cc <- paste0("obs_mb_", LADD[[nm]])
    data.table(恒等式 = sprintf("%s = sum_{b>=%s} m_b", nm, sub("HD", "", nm)),
               列 = length(cc),
               最大差 = max(abs(rowSums(s[, ..cc]) - s[[paste0("obs_", nm)]])))
  })))
idt[, 整数一致 := 最大差 == 0]
print(idt, row.names = FALSE)
stopifnot(all(idt$最大差 == 0))
cat("  → **整数の完全一致なので丸め誤差すら無い**（S3 §0.4 を本標本で再確認）。\n")
cat("    T34a の滞在時間ビンでは閉じなかった（検算4 で対比）。\n")

# 年別水準項（T23・T34a と同一）
lv <- character(0)
for (v in c("consol30", "coast", "forest")) for (k in keys[-1]) {
  n <- sprintf("L%s_%s", v, k)
  set(s, j = n, value = s[[v]] * as.integer(s$gkey == k)); lv <- c(lv, n)
}
TAGS <- c("", "c", "k", "f")
TNAM <- c("主効果", "整備率", "海岸", "森林")
MULT <- list(rep(1, N), s$consol30, s$coast, s$forest)
for (ti in seq_along(TAGS)) for (bi in seq_along(MB))
  set(s, j = paste0("M", TAGS[ti], "_", MBL[bi]),
      value = s[[MB[bi]]] * MULT[[ti]])
# HD35/34/33 の線形プール版（報告されてきた形）
for (nm in names(LADD)) {
  set(s, j = paste0("h", nm),  value = s[[paste0("obs_", nm)]])
  set(s, j = paste0("D", nm),  value = s[[paste0("obs_", nm)]] * s$consol30)
  set(s, j = paste0("G", nm),  value = s[[paste0("obs_", nm)]] * s$coast)
  set(s, j = paste0("F", nm),  value = s[[paste0("obs_", nm)]] * s$forest)
}

cat("\nビンごとの日数\n")
bs <- rbindlist(lapply(seq_along(MB), function(i) data.table(
  bin = MBL[i], 平均日数 = mean(s[[MB[i]]]), ゼロ率 = mean(s[[MB[i]]] == 0),
  最大 = max(s[[MB[i]]]), HD35の台 = MBL[i] %in% HI35, 参照 = MBL[i] == REF)))
print(bs[, .(bin, 平均日数 = round(平均日数, 3), ゼロ率 = sprintf("%.1f%%", 100 * ゼロ率),
             最大, HD35の台, 参照)], row.names = FALSE)
cat(sprintf("\nHD35 の中身: 35_36 が %.0f%%、36_38 が %.0f%%、38plus が %.0f%%（平均 %.3f 日）\n",
            100 * mean(s$obs_mb_35_36) / mean(s$obs_HD35),
            100 * mean(s$obs_mb_36_38) / mean(s$obs_HD35),
            100 * mean(s$obs_mb_38plus) / mean(s$obs_HD35), mean(s$obs_HD35)))
cat(sprintf("**35℃未満の日が窓の %.1f%% を占める**（平均 %.2f 日 / %.2f 日）。\n",
            100 * (1 - mean(s$obs_HD35) / mean(s$obs_n_days)),
            mean(s$obs_n_days) - mean(s$obs_HD35), mean(s$obs_n_days)))
cat("  **HD35 を使う報告式は、この日々に緩和効果の重みをゼロで与えている。**\n")
cat("  （`below_12` は 98.1% がゼロだが最大 41 日 —— 出穂が遅く窓が冷涼な市町村年が\n")
cat("   少数ある。参照には取らない。）\n")

# =============================================================================
# 2. 検算2 設計の階数 —— 零空間は T34a と同じ
# =============================================================================
cat("\n", strrep("=", 78), "\n2. 検算2 設計の階数\n", strrep("=", 78), "\n", sep = "")
nd <- as.matrix(demean(s[, .(obs_n_days)], fe, tol = 1e-10, iter = 10000))
ndc <- s[, .(k = uniqueN(obs_n_days)), by = city_id]
cat(sprintf("n_days: 相異値 %d 個（%s）、FE 除去後の sd = %.3e\n",
            uniqueN(s$obs_n_days), paste(sort(unique(s$obs_n_days)), collapse = "/"), sd(nd)))
cat(sprintf("  市町村内で値が2個以上ある市町村: %d / %d\n", sum(ndc$k > 1), nrow(ndc)))
stopifnot(sd(nd) < 1e-9, all(ndc$k == 1L))
cat("  → **市町村FE 単独で吸収される**（年FE は無寄与）。T34a と同一の構造。\n")

rk <- rbindlist(lapply(seq_along(TAGS), function(ti) {
  cols <- paste0("M", TAGS[ti], "_", MBL)
  X <- as.matrix(demean(s[, ..cols], fe, tol = 1e-10, iter = 10000))
  res <- if (ti == 1) max(abs(rowSums(X))) else {
    Z <- as.matrix(demean(s[, ..lv], fe, tol = 1e-10, iter = 10000))
    max(abs(qr.resid(qr(Z), rowSums(X))))
  }
  data.table(ブロック = TNAM[ti], 列 = ncol(X), 階数 = qr(X)$rank, 和の残差 = res)
}))
print(rk[, .(ブロック, 列, 階数, 和の残差 = sprintf("%.2e", 和の残差))], row.names = FALSE)
stopifnot(all(rk$階数 == length(MB) - 1L), max(rk$和の残差) < 1e-9)
cat("\n  → **4ブロックすべてが1階数ずつ落ちる。**「総日数を増やす」向きは零空間。\n")
cat("    **35 を切れ目に入れても非識別は消えない**（検算4 で恒等式は閉じているのに）。\n")
cat("    → 原因は格子ではなく**窓の作り方（市町村ごとに固定長）**である。\n")

mkrhs <- function(ref) c(unlist(lapply(TAGS, function(t)
  paste0("M", t, "_", setdiff(MBL, ref)))), lv, CTRL)
for (r in c(REF, REF2)) {
  X <- as.matrix(demean(s[, mkrhs(r), with = FALSE], fe, tol = 1e-10, iter = 10000))
  q <- qr(X)
  cat(sprintf("  参照を %-9s に取ると: 列 %d、階数 %d、pivot 恒等 %s\n",
              r, ncol(X), q$rank, identical(q$pivot, seq_len(ncol(X)))))
  stopifnot(q$rank == ncol(X), identical(q$pivot, seq_len(ncol(X))))
}
sv(rk, "rank")

# =============================================================================
# 3. 当てはめ（飽和モデルと、報告されてきた線形プール3本）
# =============================================================================
cat("\n", strrep("=", 78), "\n3. 当てはめ（参照 = ", REF, "）\n", strrep("=", 78), "\n", sep = "")
# 影響関数まで返す。**同じクラスター添字で積み上げれば2モデルの同時 VCV が作れる**
# （§8 で使う）。小標本補正は各モデルの係数に sqrt(c_m) で掛けるので、対角ブロックは
# 各モデル単独の VCV（fixest と一致。検算3）、非対角は sqrt(c_A c_B) になる。
fitm <- function(rhs) {
  allv <- unique(c("log_yield", rhs))
  MM <- as.matrix(demean(s[, ..allv], fe, tol = 1e-10, iter = 10000))
  Xt <- MM[, rhs, drop = FALSE]; Yt <- MM[, "log_yield"]
  q <- qr(Xt); kj <- ncol(Xt)
  stopifnot(q$rank == kj, identical(q$pivot, seq_len(kj)))
  b <- qr.coef(q, Yt); e <- qr.resid(q, Yt); Rinv <- chol2inv(qr.R(q))
  cc <- (N - 1) / (N - kj - K_FE) * G / (G - 1)
  IF <- sqrt(cc) * (rowsum(Xt * e, cl) %*% Rinv)      # G 行 × kj 列
  V <- crossprod(IF); dimnames(V) <- list(rhs, rhs)
  list(rhs = rhs, b = b, IF = IF, V = V, k = kj, se = setNames(sqrt(diag(V)), rhs))
}
chk <- function(P, rhs, lab) {
  M <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year", paste(rhs, collapse = " + "))),
             s, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full"),
             warn = FALSE, notes = FALSE)
  db <- max(abs(P$b - coef(M)[rhs])); ds <- max(abs(P$se - se(M)[rhs]))
  cat(sprintf("  検算3 %-10s 手組み 対 fixest: 係数 %.2e、se %.2e\n", lab, db, ds))
  stopifnot(db < 1e-10, ds < 1e-10)
}
RHS <- mkrhs(REF)
P <- fitm(RHS); chk(P, RHS, "飽和")
KB <- setdiff(MBL, REF)
cat(sprintf("\n飽和モデル: 係数 %d 本（ビン %d × 修飾 %d ＋ 水準飽和 %d ＋ 統制 %d）、FE %d\n",
            P$k, length(KB), length(TAGS), length(lv), length(CTRL), K_FE))
cat(sprintf("クラスター %d → **VCV の階数は高々 %d**。全%d係数の同時検定は引けないが、\n",
            G, G - 1L, P$k))
cat("  §9 の制約は 15 本なので問題ない（方針文書 §5.2 の警告どおり）。\n")

LIN <- lapply(names(LADD), function(nm) {
  rhs <- c(paste0(c("h", "D", "G", "F"), nm), lv, CTRL)
  Q <- fitm(rhs); chk(Q, rhs, nm); Q
})
names(LIN) <- names(LADD)

cf <- P$b; sef <- P$se
ct <- rbindlist(lapply(KB, function(b) {
  nm <- function(t) paste0("M", t, "_", b)
  data.table(bin = b, 平均日数 = mean(s[[paste0("obs_mb_", b)]]),
             主効果 = unname(cf[nm("")]),  主_t = unname(cf[nm("")] / sef[nm("")]),
             整備率 = unname(cf[nm("c")]), 整_t = unname(cf[nm("c")] / sef[nm("c")]),
             海岸 = unname(cf[nm("k")]),   森林 = unname(cf[nm("f")]),
             HD35の台 = b %in% HI35)
}))
cat(sprintf("\nビンごとの係数（参照 %s から1日移したときの効果。クラスター頑健）\n", REF))
print(ct[, .(bin, 平均日数 = round(平均日数, 2),
             主効果 = round(主効果, 7), 主_t = round(主_t, 2),
             整備率 = round(整備率, 7), 整_t = round(整_t, 2),
             海岸 = round(海岸, 7), 森林 = round(森林, 7), HD35の台)], row.names = FALSE)
cat("  **水準そのものではない**（水準は零空間）。読み方は「参照ビンから1日移す」。\n")
cat(sprintf("  （`34_35` の主効果が %.3e と偶然ほぼゼロになる。桁を落とすと 0 に見えるので\n",
            ct[bin == "34_35"]$主効果))
cat("   7桁で出している。バグではない。）\n")
sv(ct, "coef")

# =============================================================================
# 4. 検算4 HD35 は span に厳密に入る（T34a との対比）
# =============================================================================
cat("\n", strrep("=", 78), "\n4. 検算4 HD35 はビンの張る空間に入るか\n",
    strrep("=", 78), "\n", sep = "")
sp <- rbindlist(lapply(names(LADD), function(nm) {
  r <- qr.resid(qr(as.matrix(s[, ..MB])), s[[paste0("obs_", nm)]])
  data.table(指標 = nm, 残差の最大 = max(abs(r)))
}))
# T34a の滞在時間ビンでの同じ検査（対比のため同じ標本で測り直す）
BINS_A <- c("obs_bin_below_12", sprintf("obs_bin_%d_%d", seq(12, 36, 2), seq(14, 38, 2)),
            "obs_bin_38plus")
if (all(BINS_A %in% names(d))) {
  # **本標本と同じ行でなければ対比にならない**（2026年12月14日の `/code-review`
  # 所見5。初版は `d` 側で独立に complete.cases を取っていた —— たまたま同じ
  # 4,584行だったが、欠測条件が変われば黙って別標本の比較になる）。
  sa <- merge(s[, .(city_id, year)],
              d[, c("city_id", "year", BINS_A, "obs_HD35"), with = FALSE],
              by = c("city_id", "year"))
  stopifnot(nrow(sa) == N, !anyNA(sa))
  ra <- qr.resid(qr(as.matrix(sa[, ..BINS_A])), sa$obs_HD35)
  sp <- rbind(sp, data.table(指標 = "HD35（T34a の滞在時間ビン）", 残差の最大 = max(abs(ra))))
}
print(sp[, .(指標, 残差の最大 = sprintf("%.4e", 残差の最大))], row.names = FALSE)
stopifnot(max(sp[指標 %in% names(LADD)]$残差の最大) < 1e-9)
cat("  → **日数ビンでは3段とも残差ゼロ。滞在時間ビンでは 4.47 日残る。**\n")
cat("    「HD35 を +3日」というシナリオは、ここでは**ビン空間で厳密に表せる**。\n")
cat("    T34a の近似（34℃以上の滞在で代用）は要らない。\n")

# =============================================================================
# 5. 閾値のはしごと、それが飽和モデルで何になるか
# =============================================================================
cat("\n", strrep("=", 78), "\n5. 閾値ダイヤル → 名前の付いた移送率\n",
    strrep("=", 78), "\n", sep = "")
lad <- rbindlist(lapply(names(LADD), function(nm) {
  Q <- LIN[[nm]]; k <- paste0("D", nm)
  data.table(指標 = nm, 平均日数 = mean(s[[paste0("obs_", nm)]]),
             delta = unname(Q$b[k]), se = unname(Q$se[k]),
             t = unname(Q$b[k] / Q$se[k]))
}))
print(lad[, .(指標, 平均日数 = round(平均日数, 3), delta = round(delta, 7),
              se = round(se, 7), t = round(t, 2))], row.names = FALSE)
# 倍率は**3つとも有意でない推定値の比**である（t 1.73 / 1.62 / 0.86）。§8 で
# 「差 ÷ M_sat」を載せないのと同じ理由が当てはまるので、そう書いておく。
# 符号が割れたら比は意味を失うので止める（2026年12月14日の `/code-review` 所見3）。
stopifnot(all(lad$delta > 0))
cat(sprintf("\n**delta-hat は %s で %.2f 倍動く**（%.7f → %.7f）。\n",
            paste(lad$指標, collapse = "/"), max(lad$delta) / min(lad$delta),
            lad[指標 == "HD33"]$delta, lad[指標 == "HD35"]$delta))
cat("  これが「答えを変えるダイヤル」である（outline §8.3・§7.3）。既報は「4.4倍」。\n")
cat(sprintf("  **ただしこの倍率は3つとも有意でない推定値の比である**（t %.2f / %.2f / %.2f）。\n",
            lad$t[1], lad$t[2], lad$t[3]))
cat("  §8 で「差 ÷ M_sat」を載せないのと同じ理由がここにも当てはまる ——
")
cat("  **「ダイヤルがある」とは言えるが「4.36倍だ」とは言えない。**\n")
# 検算8: 端から端まで —— HD35 のプール delta-hat が既報値と一致するか
REP <- 0.00158047567     # S3 §0.6 の「端から端まで：本番 R3 のプール delta-hat」
cat(sprintf("\n検算8 HD35 のプール delta-hat: %.11f（既報 %.11f、差 %.2e）\n",
            lad[指標 == "HD35"]$delta, REP, lad[指標 == "HD35"]$delta - REP))
stopifnot(abs(lad[指標 == "HD35"]$delta - REP) < 1e-10)
cat("  → **本標本・本スクリプトは既報の本番値をそのまま再現している**（S3 §0.6）。\n")
cat("\n飽和モデルでは、このダイヤルが**ビン間の移送率**になる（参照に依らない不変量）\n")
dlt <- setNames(numeric(length(MBL)), MBL); dlt[KB] <- cf[paste0("Mc_", KB)]
bet <- setNames(numeric(length(MBL)), MBL); bet[KB] <- cf[paste0("M_", KB)]
# 不変量の se も (a1-a2) の形で取る（同一 VCV）
pse <- function(j, i, tag) {
  a <- setNames(numeric(P$k), P$rhs)
  if (j != REF) a[paste0("M", tag, "_", j)] <- 1
  if (i != REF) a[paste0("M", tag, "_", i)] <- a[paste0("M", tag, "_", i)] - 1
  v <- as.numeric(t(a) %*% P$V %*% a); c(sum(a * cf), sqrt(v))
}
prs <- list(c("35_36", "34_35"), c("34_35", "33_34"), c("33_34", "32_33"),
            c("36_38", "35_36"), c("35_36", "30_32"), c("34_35", "30_32"),
            c("33_34", "30_32"))
tr <- rbindlist(lapply(prs, function(z) {
  a <- pse(z[1], z[2], "c"); b2 <- pse(z[1], z[2], "")
  data.table(移送 = sprintf("%s → %s", z[2], z[1]),
             またぐ閾値 = paste(names(LADD)[sapply(LADD, function(H)
               xor(z[1] %in% H, z[2] %in% H))], collapse = ","),
             緩和の差 = a[1], 緩和se = a[2], 緩和t = a[1] / a[2],
             主効果の差 = b2[1], 主t = b2[1] / b2[2])
}))
print(tr[, .(移送, またぐ閾値, 緩和の差 = round(緩和の差, 7), 緩和t = round(緩和t, 2),
             主効果の差 = round(主効果の差, 7), 主t = round(主t, 2))], row.names = FALSE)
cat("  「またぐ閾値」= その移送で値が動く指標。空欄なら HD33/34/35 のどれも動かない。\n")
cat("  **35 をまたぐ移送（34_35 → 35_36）の緩和の差こそ、HD35 の delta が\n")
cat("   測っているつもりのものである。**\n")
sv(lad, "ladder"); sv(tr, "transfer")

# =============================================================================
# 6. Q（評価分布）と向き
# =============================================================================
cat("\n", strrep("=", 78), "\n6. Q と向き\n", strrep("=", 78), "\n", sep = "")
hbar <- s[, .(m = mean(obs_HD35)), by = gkey]
top5 <- hbar[order(-m)][seq_len(NTOP), sort(gkey)]
QS <- list(Q_hist = rep(TRUE, N), Q_2010 = s$gkey == "2010", Q_top5 = s$gkey %in% top5)
cat(sprintf("Q_top5 = %s\n", paste(top5, collapse = ", ")))
for (nm in names(QS))
  cat(sprintf("  %-7s n = %4d、HD35 = %.3f 日、HD34 = %.3f、HD33 = %.3f\n", nm,
              sum(QS[[nm]]), mean(s$obs_HD35[QS[[nm]]]), mean(s$obs_HD34[QS[[nm]]]),
              mean(s$obs_HD33[QS[[nm]]])))
QB <- sapply(QS, function(i) colMeans(s[i, ..MB])); rownames(QB) <- MBL
cat("\nQ ごとのビン平均日数\n")
print(data.table(bin = MBL, Q_hist = round(QB[, "Q_hist"], 3),
                 Q_2010 = round(QB[, "Q_2010"], 3), Q_top5 = round(QB[, "Q_top5"], 3),
                 `2010-hist` = round(QB[, "Q_2010"] - QB[, "Q_hist"], 3)), row.names = FALSE)

mk <- function(to, from, lab, note) {
  dv <- setNames(numeric(length(MBL)), MBL)
  dv[names(to)] <- dv[names(to)] + DELTA * to / sum(to)
  dv[names(from)] <- dv[names(from)] - DELTA * from / sum(from)
  list(lab = lab, d = dv, note = note)
}
one <- function(b) setNames(1, b)
w_hist <- QB[, "Q_hist"]
lo35 <- setdiff(MBL, HI35)
# 標本内で実際に起きた温暖化（T34a と同じ2本立て。所見4・5）
dw_raw <- QB[, "Q_2010"] - QB[, "Q_hist"]
nd10 <- mean(s$obs_n_days[QS$Q_2010]) - mean(s$obs_n_days[QS$Q_hist])
cat(sprintf("\n温暖化の向き（生の断面差）: 合計 %+.5f 日 = 平均 n_days の差 %+.5f\n",
            sum(dw_raw), nd10))
stopifnot(abs(sum(dw_raw) - nd10) < 1e-9)
cat("  **n_days は市町村内で一定なので、この差はまるごと標本構成である**\n")
cat("  （2010年に居るのは 196/209 市町村。T34a の所見4）。\n")
c10 <- unique(s$city_id[QS$Q_2010]); sw <- s[city_id %in% c10]
mbm <- sw[, lapply(.SD, mean), by = city_id, .SDcols = MB]
m10 <- sw[gkey == "2010", c("city_id", MB), with = FALSE]
setnames(mbm, MB, paste0("mu_", MBL))
jj <- merge(m10, mbm, by = "city_id", all.x = TRUE)
stopifnot(nrow(jj) == nrow(m10), !anyNA(jj))
dw_win <- setNames(colMeans(as.matrix(jj[, ..MB]) -
                            as.matrix(jj[, paste0("mu_", MBL), with = FALSE])), MBL)
cat(sprintf("  市町村内で取り直すと      : 合計 %+.5f 日、生との相関 %.4f\n",
            sum(dw_win), cor(dw_raw, dw_win)))
# 射影（総量成分を落とす）→ **HD35 がちょうど +DELTA 日 増えるように規格化**
mkw <- function(v) { v2 <- v - sum(v) / length(v); v2 * (DELTA / sum(v2[HI35])) }
dw6 <- mkw(dw_raw); dw6w <- mkw(dw_win)
DIRS <- list(
  mk(one("35_36"), one(REF),      "D1 最頻ビンから",   "30_32（最頻）が3日手放し 35_36 が受ける"),
  mk(one("35_36"), one("34_35"),  "D2 35の線を越える", "34_35 → 35_36。**HD34 は動かない**"),
  mk(one("34_35"), one("33_34"),  "D3 34の線を越える", "33_34 → 34_35。**HD35 は動かない**"),
  mk(one("33_34"), one(REF),      "D4 33の線を越える", "30_32 → 33_34。**HD35 も HD34 も動かない**"),
  mk(w_hist[HI35], w_hist[lo35],  "D5 全体から按分",   "35未満すべてが手放し 35以上が Q_hist の比で受ける"),
  list(lab = "D6 標本内の温暖化", d = dw6,
       note = "Q_2010 − Q_hist（生の断面差）を射影・規格化。**標本構成と交絡**"),
  list(lab = "D6w 市町村内の温暖化", d = dw6w,
       note = "各市町村の2010年 − 自身の平均。**構成を落とした版**"),
  list(lab = "D0 総量を増やす", d = { v <- setNames(numeric(length(MBL)), MBL)
       v[HI35] <- DELTA * w_hist[HI35] / sum(w_hist[HI35]); v },
       note = "HD35 に3日足すだけ（**零空間 ＝ 識別されない**）")
)
# 支持の診断（T34a 所見3 の修正版。受け取る側は**ビン別の最大**）
feas <- function(dv, qi) {
  neg <- dv[dv < -1e-12]; if (!length(neg)) return(NA_real_)
  M <- as.matrix(s[qi, paste0("obs_mb_", names(neg)), with = FALSE]); need <- -neg
  mean(rowSums(pmin(M, rep(need, each = nrow(M)))) / sum(need))
}
extrap <- function(dv, qi) {
  pos <- dv[dv > 1e-12]; if (!length(pos)) return(NA_real_)
  max(pos / colMeans(s[qi, paste0("obs_mb_", names(pos)), with = FALSE]))
}
dHD <- function(dv, nm) sum(dv[LADD[[nm]]])
dtab <- rbindlist(lapply(DIRS, function(z) as.data.table(c(
  list(向き = z$lab, 合計 = sum(z$d), 保存 = abs(sum(z$d)) < 1e-9,
       dHD35 = dHD(z$d, "HD35"), dHD34 = dHD(z$d, "HD34"), dHD33 = dHD(z$d, "HD33"),
       実行率 = feas(z$d, QS$Q_hist), 外挿度 = extrap(z$d, QS$Q_hist)),
  as.list(round(z$d, 4))))))
cat("\n向きベクトル d_b（日）と、3つの指標が報告する変化量\n")
print(dtab[, .(向き, 合計 = round(合計, 6), 保存,
               dHD35 = round(dHD35, 3), dHD34 = round(dHD34, 3), dHD33 = round(dHD33, 3),
               実行率 = fifelse(is.na(実行率), "—", sprintf("%.1f%%", 100 * 実行率)),
               外挿度 = sprintf("%.1f倍", 外挿度))], row.names = FALSE)
cat("\n**D3・D4 は HD35 の値を1日も動かさない。** 報告式はこの温暖化を「起きていない」\n")
cat("  と採点する。D2 は逆に HD35 だけが +3 と言い HD34 は何も言わない。\n")
cat("  → **同じ『気温が上がる』でも、どの指標が反応するかは向きで決まる。**\n")
d6r <- dtab[向き == "D6 標本内の温暖化"]
cat(sprintf("\n**標本内で実際に起きた温暖化（D6）は、HD35 が +%.0f 日 のとき HD34 が +%.2f 日・\n",
            d6r$dHD35, d6r$dHD34))
cat(sprintf("  HD33 が +%.2f 日 動く。** 33℃の線を越える質量は 35℃の線を越える質量の\n", d6r$dHD33))
cat(sprintf("  **%.1f 倍**である。閾値をどこに置くかは、実際の温暖化パターンに対して\n",
            d6r$dHD33 / d6r$dHD35))
cat("  中立ではない（これが §5 の delta ダイヤル 4.36倍 と対になる）。\n")
cat(sprintf("\n外挿度は最大でも %.1f 倍で、T34a の滞在時間軸（3.0倍）より**支持の内側にある**。\n",
            max(dtab$外挿度)))
cat("  日数はビンあたりの平均が大きいので、3日 の移送が外挿になりにくい。\n")
for (z in DIRS) cat(sprintf("  %-20s %s\n", z$lab, z$note))
sv(dtab, "direction")

# =============================================================================
# 7. theta_Q（収量側）
# =============================================================================
cat("\n", strrep("=", 78), "\n7. theta_Q（収量の変化）\n", strrep("=", 78), "\n", sep = "")
avec <- function(dv, qi, rhs, ref, tags = TAGS) {
  a <- setNames(numeric(length(rhs)), rhs)
  # TAGS の先頭は "" なので**名前で引いてはいけない**（x[""] は NA を返す）
  mm <- c(1, mean(s$consol30[qi]), mean(s$coast[qi]), mean(s$forest[qi]))
  kb <- setdiff(MBL, ref)
  for (t in tags) a[paste0("M", t, "_", kb)] <- dv[kb] * mm[match(t, TAGS)]
  a
}
TH <- rbindlist(lapply(names(QS), function(qn) rbindlist(lapply(DIRS, function(z) {
  a <- avec(z$d, QS[[qn]], P$rhs, REF)
  th <- sum(a * cf); v <- as.numeric(t(a) %*% P$V %*% a)
  data.table(Q = qn, 向き = z$lab, 保存 = abs(sum(z$d)) < 1e-9,
             dHD35 = dHD(z$d, "HD35"), theta = th, se = sqrt(v), t = th / sqrt(v),
             lo = th - 1.96 * sqrt(v), hi = th + 1.96 * sqrt(v))
}))))
print(TH[, .(Q, 向き, 保存, dHD35 = round(dHD35, 2), theta = pct(theta), se = pct(se),
             t = round(t, 2), CI = sprintf("[%s, %s]", pct(lo), pct(hi)))], row.names = FALSE)
cat("\n**D0 は参照の取り方だけで決まる（検算5）。数値として読んではいけない。**\n")
FEAS <- dtab[保存 == TRUE & 外挿度 < 10]$向き
cat(sprintf("\n外挿度 < 10 倍の保存の向き: %s\n", paste(FEAS, collapse = "、")))
cat("  （絞り込みの規則は結果を見る前に言える1本だけにする。実行率は参考列。T34a 所見3）\n")
for (qn in names(QS)) {
  g <- TH[Q == qn & 保存 == TRUE]; gf <- g[向き %in% FEAS]
  g3 <- g[abs(dHD35 - DELTA) < 1e-9]
  cat(sprintf("  %-7s 保存全体 %s 〜 %s（幅 %s）／ 外挿度<10 幅 %s ／ HD35 が +3 の向きだけ %s 〜 %s（**幅 %s**）\n",
              qn, pct(min(g$theta)), pct(max(g$theta)), pct(max(g$theta) - min(g$theta)),
              pct(max(gf$theta) - min(gf$theta)),
              pct(min(g3$theta)), pct(max(g3$theta)), pct(max(g3$theta) - min(g3$theta))))
}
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
sv(TH, "theta")

# =============================================================================
# 8. 本体 —— 報告式が取り逃す緩和効果
# =============================================================================
cat("\n", strrep("=", 78), "\n8. 本体: HD35 が与える緩和効果 対 飽和モデルの答え\n",
    strrep("=", 78), "\n", sep = "")
cat("飽和モデルの緩和効果  M_sat(d) = sum_b d_b * delta_b （整備率1単位あたり）\n")
cat("HD35 が与える緩和効果 M_35(d)  = delta-hat_HD35 * dHD35(d)\n")
cat("**sum_b d_b = 0 なら M_sat は参照に依らない。M_35 は定義上そもそも依らない。**\n")
cat("\n**方針文書 §5.2 が見込んでいた「報告値のうち X% は 35℃未満の日に帰属する」は\n")
cat("  書けない。その X% は識別されないからである。** ビン別の寄与 d_b*delta_b は\n")
cat("  参照依存で（T34a 所見2）、sum_b d_b = 0 でも部分和 sum_{b<35} d_b は一般に\n")
cat("  ゼロでないので、分子と分母に割った時点で不変性が壊れる。評価分布 Q を重みに\n")
cat("  取っても sum_b Q_b = n_days != 0 なので同じである。**不変なのは下の「差」だけ。**\n")
cat("差の se は**2モデルの影響関数を積み上げた同時クラスター VCV** から取る。\n")
cat("  （HD35 は飽和設計の span に厳密に入る（検算4）ので、両方を1本の式に入れる\n")
cat("   ことはできない。別々に当てはめて影響関数を積むのが唯一の道である。）\n")
Q35 <- LIN$HD35
# --- 差は実は**飽和モデルの係数だけの線形汎関数**である（検算6）-------------
#
#   HD35 の設計 X_B は飽和設計 X_A の span に厳密に入る（検算4）ので X_B = X_A S。
#   すると X_B'y = S'X_A'y = S'(X_A'X_A) b_A なので
#
#       b_B = (X_B'X_B)^{-1} X_B'X_A * b_A  =:  T b_A        （厳密な恒等式）
#
#   ＝ **b_B は y に b_A を通してしか依存しない。** したがって
#
#       gap = a'b_A - g'b_B = (a - T'g)' b_A
#
#   で、**同時 VCV は要らない**（V_A だけで分散が出る）。
#   2026年12月14日の `/code-review medium` 所見4 —— 初版は同時 VCV の非対角
#   ブロックを独立に検証しておらず、「対角ブロックが一致する」という**構成上
#   必ず通る検算**しか置いていなかった。ここでは代数の恒等式で裏を取る。
MMB <- as.matrix(demean(s[, unique(c("log_yield", Q35$rhs)), with = FALSE],
                        fe, tol = 1e-10, iter = 10000))
MMA <- as.matrix(demean(s[, unique(c("log_yield", P$rhs)), with = FALSE],
                        fe, tol = 1e-10, iter = 10000))
XB <- MMB[, Q35$rhs, drop = FALSE]; XA <- MMA[, P$rhs, drop = FALSE]
Tm <- solve(crossprod(XB), crossprod(XB, XA))        # k_B × k_A
cat(sprintf("\n検算6 b_B = T b_A（入れ子の恒等式）: 最大差 %.2e（係数の最大 %.2e に対して）\n",
            max(abs(as.numeric(Tm %*% P$b) - Q35$b)), max(abs(Q35$b))))
stopifnot(max(abs(as.numeric(Tm %*% P$b) - Q35$b)) < 1e-10)
# 同時 VCV（影響関数を積む版）。**上の恒等式があるので検証可能になった。**
IFJ <- cbind(P$IF, Q35$IF); VJ <- crossprod(IFJ); off <- P$k
cB <- (N - 1) / (N - Q35$k - K_FE) * G / (G - 1)
cA <- (N - 1) / (N - P$k - K_FE) * G / (G - 1)
X1 <- VJ[seq_len(P$k), off + seq_len(Q35$k)] / sqrt(cA * cB)   # 補正を外した非対角
X2 <- (P$V / cA) %*% t(Tm)                                     # 恒等式どおりに作った値
eo <- max(abs(X1 - X2)) / max(abs(X2))
cat(sprintf("  同時VCV の**非対角**ブロック 対 V_A^0 T'（相対）: %.2e\n", eo))
cat(sprintf("  V_B 対 T V_A^0 T'（相対）: %.2e\n",
            max(abs(Q35$V / cB - Tm %*% (P$V / cA) %*% t(Tm))) / max(abs(Q35$V / cB))))
cat("  → **一致しない。そしてそれは誤りではない。** b_B = T b_A は係数については\n")
cat("    厳密だが、**サンドイッチの中身は模型Bが自分の残差 e_B を使う**ので\n")
cat("    e_B = e_A + (P_A - P_B)y の分だけずれる（どちらも妥当な推定量だが\n")
cat("    有限標本では別物）。\n")
cat("  → **だから本番は入れ子の経路にする** —— b_B が b_A の厳密な関数である以上、\n")
cat("    gap = (a - T'g)'b_A の分散は V_A だけで書けて、模型Bの残差を持ち込む\n")
cat("    理由が無い。**同時 VCV 版は参考列として併記する。**\n")
cat(sprintf("    小標本補正も1つで済む（c_飽和 = %.5f。同時版は c_HD35 = %.5f との\n", cA, cB))
cat("    幾何平均という標準の無い選択が要った）。\n")
i35 <- off + match("DHD35", Q35$rhs)
g35 <- setNames(numeric(Q35$k), Q35$rhs)
mit <- rbindlist(lapply(DIRS, function(z) {
  if (abs(sum(z$d)) > 1e-9) return(NULL)                    # 保存の向きだけ
  a <- avec(z$d, QS$Q_hist, P$rhs, REF, tags = "c")         # delta ブロックだけ
  a <- a / mean(s$consol30[QS$Q_hist])                      # 整備率1単位あたりに直す
  g <- g35; g["DHD35"] <- dHD(z$d, "HD35")
  aa <- a - as.numeric(t(Tm) %*% g)                         # 入れ子の合成ベクトル
  gap <- sum(aa * cf)
  v  <- as.numeric(t(aa) %*% P$V %*% aa)                    # 本番（V_A だけ）
  w <- numeric(ncol(IFJ)); w[seq_len(P$k)] <- a; w[i35] <- -g["DHD35"]
  v2 <- as.numeric(t(w) %*% VJ %*% w)                       # 同時 VCV 版
  data.table(向き = z$lab, dHD35 = dHD(z$d, "HD35"),
             M_sat = sum(a * cf), M_35 = unname(Q35$b["DHD35"] * dHD(z$d, "HD35")),
             差 = gap, se = sqrt(v), se_同時 = sqrt(v2),
             t = gap / sqrt(v), p = 2 * pnorm(-abs(gap / sqrt(v))))
}))
cat(sprintf("\n  検算6b 差の点推定が2通りで一致: 最大差 %.2e\n",
            max(abs(mit$差 - (mit$M_sat - mit$M_35)))))
stopifnot(max(abs(mit$差 - (mit$M_sat - mit$M_35))) < 1e-12)
cat(sprintf("  **se は2通りで最大 %.1f%% 違う**（小標本補正の取り方の差は 0.4%% しか\n",
            100 * max(abs(mit$se_同時 / mit$se - 1))))
cat("  無いので、残りは**模型B が自分の残差 e_B を使うことの差である**）。\n")
cat("  **どちらの経路でも有意にはならないので、結論は取り方に依らない。**\n")
print(mit[, .(向き, dHD35 = round(dHD35, 2), M_sat = pct(M_sat), M_35 = pct(M_35),
              差 = pct(差), se = pct(se), t = round(t, 2), p = signif(p, 3))],
      row.names = FALSE)
cat("\n単位: 整備率を 0 → 1 に動かしたときの対数収量の変化（％表示）。\n")
cat(sprintf("\n**差はどの向きでも有意にならない**（p %.2f 〜 %.2f）。飽和モデルのビン別\n",
            min(mit$p), max(mit$p)))
cat("  delta_b は個別には精度が足りない。**§9 の同時検定が棄却するのと矛盾しない** ——\n")
cat("  同時検定は個別の対比に無い検出力を持つ。\n")
cat("  → **言えるのは「重み関数は棄却される」までで、「何割を取り逃しているか」は\n")
cat("    言えない。** 比（差 / M_sat）は分母が有意でないので**載せない**。\n")
z34 <- mit[abs(dHD35) < 1e-9]
if (nrow(z34)) {
  cat("\n**HD35 が 1日も動かない向き（D3・D4）では M_35 は定義上ちょうど 0 である。**\n")
  for (i in seq_len(nrow(z34)))
    cat(sprintf("  %-20s 飽和モデルは %s（t %.2f、p %.4f）と言う。**報告式は 0 と言う。**\n",
                z34$向き[i], pct(z34$M_sat[i]), z34$t[i], z34$p[i]))
  cat("  **ただし飽和モデルの側も有意ではない。** 言えるのは「報告式は構造上ゼロしか\n")
  cat("  返せない」という**設計の性質**であって、「本当は効果がある」ではない。\n")
  tq <- function(l) TH[Q == "Q_hist" & 向き == l]
  cat(sprintf("  収量側（theta。§7）では D4 が %s（t %.2f）、D1 が %s（t %.2f）で\n",
              pct(tq("D4 33の線を越える")$theta), tq("D4 33の線を越える")$t,
              pct(tq("D1 最頻ビンから")$theta), tq("D1 最頻ビンから")$t))
  cat("  符号が逆になる —— **そこは精度がある。**\n")
}
sv(mit, "mitigation")

# =============================================================================
# 9. 制約検定 —— HD35 の重み関数は棄却されるか
# =============================================================================
cat("\n", strrep("=", 78), "\n9. 検算7 HD35 の重み関数（線形制約の検定）\n",
    strrep("=", 78), "\n", sep = "")
cat("H0: 35未満のビンは参照と同じ係数（＝ 参照を落とした設計で 0）かつ\n")
cat("    35以上の3ビンは互いに等しい。**これが HD35 を使うことの中身である。**\n")
cat(sprintf("F の分母自由度は **G-1 = %d** を取る（クラスター VCV のときの fixest の\n", G - 1L))
cat("約束。S3 §6.2 の所見1 で p がずれた件と同じ扱い）。\n")
mkR <- function(tag) {
  lo <- setdiff(lo35, REF)
  rows <- lapply(lo, function(b) { r <- setNames(numeric(P$k), P$rhs)
    r[paste0("M", tag, "_", b)] <- 1; r })
  rows <- c(rows, lapply(HI35[-1], function(b) { r <- setNames(numeric(P$k), P$rhs)
    r[paste0("M", tag, "_", b)] <- 1; r[paste0("M", tag, "_", HI35[1])] <- -1; r }))
  do.call(rbind, rows)
}
wald <- function(R) {
  Rb <- as.numeric(R %*% cf); q <- nrow(R)
  W <- as.numeric(t(Rb) %*% solve(R %*% P$V %*% t(R)) %*% Rb)
  data.table(制約数 = q, F = W / q, df2 = G - 1L,
             p = pf(W / q, q, G - 1L, lower.tail = FALSE))
}
res <- rbindlist(lapply(seq_along(TAGS), function(ti)
  cbind(ブロック = TNAM[ti], wald(mkR(TAGS[ti])))))
print(res[, .(ブロック, 制約数, F = round(F, 3), df2, p = signif(p, 4))], row.names = FALSE)
cat("\n内訳（35未満がゼロ / 35以上が等しい、を別々に）\n")
res2 <- rbindlist(lapply(seq_along(TAGS), function(ti) {
  R <- mkR(TAGS[ti]); nlo <- length(setdiff(lo35, REF))
  rbind(cbind(ブロック = TNAM[ti], 部分 = "35未満は参照と同じ", wald(R[seq_len(nlo), , drop = FALSE])),
        cbind(ブロック = TNAM[ti], 部分 = "35以上は互いに等しい",
              wald(R[nlo + seq_len(nrow(R) - nlo), , drop = FALSE])))
}))
print(res2[, .(ブロック, 部分, 制約数, F = round(F, 3), p = signif(p, 4))], row.names = FALSE)
# --- 検算9: 疎なビンが棄却を担いでいないか ---------------------------------
# 35℃未満には**ゼロ率 93.5% の `14_16` のようなビンが混ざっている**。そこに
# 係数が立つと制約は棄却されるが、それは「35℃未満に重みゼロを与えたのが誤り」
# という読み方を支えない。**入れ子のビン集合で測り直す。**
cat("\n検算9 疎なビンを落としても棄却が残るか（35以上の等値制約2本は常に含む）\n")
zr <- setNames(sapply(MB, function(cn) mean(s[[cn]] == 0)), MBL)
mkR2 <- function(tag, lo) {
  rows <- lapply(lo, function(b) { r <- setNames(numeric(P$k), P$rhs)
    r[paste0("M", tag, "_", b)] <- 1; r })
  rows <- c(rows, lapply(HI35[-1], function(b) { r <- setNames(numeric(P$k), P$rhs)
    r[paste0("M", tag, "_", b)] <- 1; r[paste0("M", tag, "_", HI35[1])] <- -1; r }))
  do.call(rbind, rows)
}
LO <- setdiff(lo35, REF)
trim <- rbindlist(lapply(list(c("全13本", 1.01), c("ゼロ率 <= 50%", 0.5),
                              c("ゼロ率 <= 20%", 0.2)), function(z) {
  lo <- LO[zr[LO] <= as.numeric(z[2])]
  rbindlist(lapply(c(1L, 2L), function(ti)
    cbind(ビン集合 = z[1], 残す本数 = length(lo), ブロック = TNAM[ti],
          wald(mkR2(TAGS[ti], lo)))))
}))
print(trim[, .(ビン集合, 残す本数, ブロック, 制約数, F = round(F, 3), p = signif(p, 4))],
      row.names = FALSE)
cat("\n  → **主効果の棄却は頑健**（どの集合でも p <= 8e-06）。\n")
cat("    **整備率の棄却は頑健でない** —— 疎なビンを落とすと p 2.0e-11 → 0.013 → 0.113。\n")
loo <- rbindlist(lapply(LO, function(b) {
  w <- wald(mkR2("c", setdiff(LO, b)))
  data.table(落としたビン = b, ゼロ率 = zr[b], F = w$F, p = w$p)
}))[order(-p)]
cat("\n  整備率ブロックの leave-one-out（1本だけ落として測り直す）\n")
print(loo[, .(落としたビン, ゼロ率 = sprintf("%.1f%%", 100 * ゼロ率),
              F = round(F, 3), p = signif(p, 4))], row.names = FALSE)
B1 <- loo$落としたビン[1]
cat(sprintf("  → **`%s` 1本（ゼロ率 %.1f%%、平均 %.3f 日）を落とすだけで p が %.1e → %.4f に動く。**\n",
            B1, 100 * loo$ゼロ率[1], mean(s[[paste0("obs_mb_", B1)]]),
            res[ブロック == "整備率"]$p, loo$p[1]))
cat(sprintf("  （次に大きいのは `%s` の %.1e）\n", loo$落としたビン[2], loo$p[2]))
cat(sprintf("  その係数は t %+.2f だが、**%s行のうち %.1f%% にしか非ゼロの回帰子が無い**。\n",
            ct[bin == B1]$整_t, format(N, big.mark = ","), 100 * (1 - zr[B1])))
cat("  → **緩和（整備率）の重み関数については「棄却される」と書けない。**\n")
cat("    書けるのは**収量の応答（主効果）について**だけである。\n")
sv(trim, "trim"); sv(loo, "loo")

cat("\n**主効果ブロックでは棄却され、棄却の在りかも分かれている:**\n")
q1 <- function(b, pt) res2[ブロック == b & 部分 == pt]$p
cat(sprintf("  「35以上の3ビンは互いに等しい」は p %.3f で**棄却されない**。\n",
            q1("主効果", "35以上は互いに等しい")))
cat(sprintf("  「35未満は参照と同じ」は p %.1e で**強く棄却され、疎なビンを落としても残る**\n",
            q1("主効果", "35未満は参照と同じ")))
cat(sprintf("  （検算9。ゼロ率 20%% 以下の5本だけでも p %.1e）。\n",
            trim[ビン集合 %like% "20%" & ブロック == "主効果"]$p))
cat("  → **収量の応答について、HD35 の誤りは 35〜36・36〜38・38以上 をひとまとめに\n")
cat("    したことではない。35℃未満の日に重みゼロを与えたことである。**\n")
cat(sprintf("\n**整備率ブロックは額面では棄却されるが（p %.1e）、それは1本の疎なビンが\n",
            res[ブロック == "整備率"]$p))
cat("  担いでいる**（検算9）。**緩和の重み関数については棄却を主張しない。**\n")
cat(sprintf("  （海岸ブロックだけ「35以上は等しい」も p %.4f で棄却される。海岸の修飾は\n",
            q1("海岸", "35以上は互いに等しい")))
cat("   高温側の中でも一様でない。）\n")
cat("  **棄却は「どの重み関数が正しいか」を言わない。** 言えるのは 1[b>=35] では\n")
cat("  ないことまでで、代わりに何を使うべきかは本稿の射程の外である。\n")
sv(rbind(cbind(res, 部分 = "全体"), res2[, .(ブロック, 制約数, F, df2, p, 部分)]), "restrict")

# =============================================================================
# 10. 検算5 参照ビンの取り方に依らないこと
# =============================================================================
cat("\n", strrep("=", 78), "\n10. 検算5 参照ビン（", REF, " 対 ", REF2, "）\n",
    strrep("=", 78), "\n", sep = "")
RHS2 <- mkrhs(REF2); P2 <- fitm(RHS2)
dw6u <- dw_raw * (DELTA / sum(dw_raw[HI35]))    # 射影前（質量保存でない）
INVD <- c(DIRS, list(list(lab = "D6 射影前（参考）", d = dw6u, note = "")))
inv <- rbindlist(lapply(INVD, function(z) {
  a1 <- avec(z$d, QS$Q_hist, P$rhs,  REF)
  a2 <- avec(z$d, QS$Q_hist, P2$rhs, REF2)
  m1 <- avec(z$d, QS$Q_hist, P$rhs,  REF,  tags = "c")
  m2 <- avec(z$d, QS$Q_hist, P2$rhs, REF2, tags = "c")
  data.table(向き = z$lab, 保存 = abs(sum(z$d)) < 1e-9,
             theta1 = sum(a1 * P$b), theta2 = sum(a2 * P2$b),
             M1 = sum(m1 * P$b), M2 = sum(m2 * P2$b))
}))
inv[, `:=`(theta差 = theta2 - theta1, M差 = M2 - M1)]
print(inv[, .(向き, 保存, theta1 = pct(theta1), theta2 = pct(theta2),
              theta差 = sprintf("%+.3e", theta差), M差 = sprintf("%+.3e", M差))],
      row.names = FALSE)
stopifnot(max(abs(inv[保存 == TRUE]$theta差)) < 1e-10,
          max(abs(inv[保存 == TRUE]$M差)) < 1e-10,
          all(abs(inv[保存 == FALSE]$theta差) > 1e-8))
cat("\n  → **質量保存の向きは theta も緩和効果 M も参照に依らない**（最大 ",
    sprintf("%.3e", max(abs(inv[保存 == TRUE]$theta差))), "）。\n", sep = "")
cat("    **D0 と射影前の D6 だけ動く** ＝ 総量方向はデータから出ていない。\n")
sv(inv, "invariance")

# =============================================================================
# 11. T23 の4形との比較 —— 摂動が厳密に一致する
# =============================================================================
cat("\n", strrep("=", 78), "\n11. T23 の4形との比較（HD35 を +", DELTA, " 日、Q_hist）\n",
    strrep("=", 78), "\n", sep = "")
t23f <- file.path(OUT, "t23_theta.csv")
cmp <- NULL
if (!file.exists(t23f)) {
  cat("**t23_theta.csv が無いので比較は飛ばす**（t23_scenario_target.R を先に回す）\n")
} else {
  t23 <- fread(t23f, encoding = "UTF-8")[Q == "Q_hist" & Delta == DELTA]
  stopifnot(nrow(t23) == 4L)
  g3 <- TH[Q == "Q_hist" & 保存 == TRUE & abs(dHD35 - DELTA) < 1e-9]
  stopifnot(nrow(g3) >= 2L)
  cmp <- rbind(t23[, .(出所 = "T23 関数形", 名 = spec, theta, se, t)],
               g3[,  .(出所 = "T34b 向き",  名 = 向き,  theta, se, t)])
  print(cmp[, .(出所, 名, theta = pct(theta), se = pct(se), t = round(t, 2))], row.names = FALSE)
  w23 <- max(t23$theta) - min(t23$theta); wdir <- max(g3$theta) - min(g3$theta)
  cat(sprintf("\n関数形の幅（T23 の4形）      : %s 〜 %s → **%s**\n",
              pct(min(t23$theta)), pct(max(t23$theta)), pct(w23)))
  cat(sprintf("向きの幅（HD35 が +%d の向き）: %s 〜 %s → **%s**\n",
              DELTA, pct(min(g3$theta)), pct(max(g3$theta)), pct(wdir)))
  cat(sprintf("\n**比は %.1f 倍。今回は換算が要らない** —— 恒等式が閉じているので\n", wdir / w23))
  cat(sprintf("  どちらも「HD35 を +%d 日」という**同一の摂動**である（T34a の 7.5倍／2.9倍 は\n", DELTA))
  cat("  摂動の大きさが違うものの比較だった。所見1）。\n")
  cat(sprintf("  基準: HD35 の平均 %.3f 日 → 基準比 %+.1f%%（T23 と完全に同じ）\n",
              mean(s$obs_HD35), 100 * DELTA / mean(s$obs_HD35)))
  gall <- TH[Q == "Q_hist" & 保存 == TRUE]
  wall <- max(gall$theta) - min(gall$theta)
  cat("\n**T34a の『向き > 関数形』はここでは再現しない。** 摂動をそろえると同程度\n")
  cat(sprintf("  （%.1f 倍）である。**軸によって答えが違う** —— 滞在時間軸では向きの幅が\n",
              wdir / w23))
  cat("  関数形の幅を上回り（2.9倍。T34a §0.3）、日数軸では上回らない。\n")
  cat("  **「向きの自由度の方が大きい」と一般には書けない。**\n")
  cat(sprintf("\nただし上の幅は**「HD35 が +%d 日」と報告される向きだけ**に絞ったものである。\n", DELTA))
  cat(sprintf("  識別される質量保存の向き全体では %s 〜 %s → **%s（関数形の %.1f 倍）**で、\n",
              pct(min(gall$theta)), pct(max(gall$theta)), pct(wall), wall / w23))
  cat("  **広がった分の向き（D3・D4）を HD35 は『変化なし』と採点する。**\n")
  cat("  → **本当の問題は幅の倍率ではなく、指標が見えない向きがあることである。**\n")
  sv(cmp, "compare")
}

# =============================================================================
# 12. 出力
# =============================================================================
cat("\n", strrep("=", 78), "\n12. 出力\n", strrep("=", 78), "\n", sep = "")
sv(bs, "bins")
OUTS <- c("t34b_bins", "t34b_rank", "t34b_coef", "t34b_ladder", "t34b_transfer",
          "t34b_direction", "t34b_theta", "t34b_mitigation", "t34b_restrict",
          "t34b_trim", "t34b_loo", "t34b_invariance")
if (!is.null(cmp)) OUTS <- c(OUTS, "t34b_compare")
have <- sort(sub("\\.csv$", "", grep("^t34b_.*\\.csv$", list.files(OUT), value = TRUE)))
miss <- setdiff(OUTS, have); extra <- setdiff(have, OUTS)
cat(sprintf("一覧 %d 本: %s\n", length(OUTS), paste(sort(OUTS), collapse = ", ")))
if (!length(miss) && !length(extra)) cat("一覧と実際の出力が一致\n") else {
  if (length(miss))  cat(sprintf("**不一致: 出ていない: %s**\n", paste(miss, collapse = ", ")))
  if (length(extra)) cat(sprintf("**不一致: 一覧に無い: %s**\n", paste(extra, collapse = ", ")))
}
fin()
