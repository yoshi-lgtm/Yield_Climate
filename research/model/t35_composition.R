# =============================================================================
# T35: scalar-on-composition（方針文書 261206 §5.1 第2段・§5.4）
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t35_composition.R
#
# 出力 : research/model/output/t35_{parts,zero,rank,clr,delta,theta,qdep,
#        basis,identity,tradeoff}.csv と t35_log.txt
#
# -----------------------------------------------------------------------------
# 何をするか
#
#   日数ビン `obs_mb_*`（S3。切れ目に 33・34・35）を `obs_n_days` で閉じて
#   **組成（composition）** にし、ilr 変換してから OLS で当てはめる。
#
#     w_itb = m_itb / n_days_it,   sum_b w_itb = 1 （厳密。検算1）
#     z_it  = ilr(w_it) = V' clr(w_it)   （V は clr 空間の正規直交基底。検算3）
#
#     log y_it = a_i + t_t + sum_j [b_j + d_j c_i + g_j coast + e_j forest] z_itj
#                + X' theta + eps
#
#   ilr は**決定的な固定線形写像**なので、その後は普通の OLS であり、FWL が効く
#   （方針文書 §0.4。Trinh et al. §3 の明言）。ペナルティは使わない。
#
# -----------------------------------------------------------------------------
# 取れるもの1：**零空間が構成的に消える**
#
#   T34a・T34b では sum_b m_b = n_days が市町村FE に吸収されるため、ビン列の和が
#   ゼロになり「総量を増やす」向きが設計の零空間に落ちた（4ブロックとも1階数ずつ
#   欠落し、参照ビンを落として正規化する必要があった）。
#
#   **組成にすると、この問題はそもそも起きない。** シェアは定義で和が 1 なので
#   「総量を増やす」向きが**存在しない**。ilr は D-1 本の自由座標なので、
#   **参照を落とさずに満階数**になる（検算2）。
#
#   > **T34a・T34b の「+3日 は識別されない」は、組成の言葉では
#   > 「その estimand は組成の関数ではない」である。**
#
# 取れるもの2：**Q がモデルに内生的に入る**
#
#   モデルは z について線形だが、z は w について非線形（対数比）なので、
#   **同じ日数の動かし方でも出発点の分布によって効果が変わる**。T34b では
#   theta_Q が Q をほとんど区別しなかった（Q_hist −0.376% 対 Q_2010 −0.361%）。
#   **組成版では区別する**（§7）。T23・T32 の「報告式は Q を区別できない」という
#   否定的結果に対する**構成的な対**である。
#
# -----------------------------------------------------------------------------
# 取れないもの：**零置換の delta が閾値ダイヤルを置き換える**（本体。§5）
#
#   log-ratio は正の成分しか扱えない。そして**本パネルの右裾はゼロだらけ**である。
#   しかもそのゼロ率には**構造がある** —— T34b が示した恒等式
#   HD35 = sum_{b>=35} m_b より、
#
#     > **「>=35 の部分がゼロ」である行は「HD35 = 0」である行とちょうど一致する**
#     > （検算2b。4,584行すべてで一致）。
#
#   つまり**部分のゼロ率は対応する閾値指標のゼロ率そのもの**（>=35 なら 37.1%）で、
#   **涼しい側をいくら粗くしても下がらない**（3分割にしても 37.6%）。下げるには
#   >=35 を下の部分に併合するしかなく、それは本稿の主題である35℃の解像度を捨てる
#   ことになる。**方針文書 §3.5 の「ここで止まる」の、日数軸での正確な形である。**
#
#   零置換（乗法的置換）は使えるが、**delta が新しい研究者のダイヤルになる。**
#   本スクリプトは delta を**3値事前固定**して感度表を出す（§5）。
#
# -----------------------------------------------------------------------------
# 恒等式は閉じない（T34b で閉じたものを手放す）
#
#   HD35 は**日数**なのでシェアの線形結合にならない（方針文書 §5.2）。検算6 で
#   残差を出す。**ただし §3.1 の4項恒等式（汚染分解）は生きている** —— ilr が
#   決定的な線形写像なので FWL がそのまま効くためである（§0.4）。
#   **手放すのは「報告 estimand をビン係数の加重和に書く」方の恒等式だけ**である。
#
#   → **「scalar-on-distribution をやった」とは書かない**（方針文書 §5.4）。
#     やったのは scalar-on-**composition** であり、密度版（第3段）はやらない。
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
# **古い t35_*.csv を先に消す。** 出力ディレクトリは実行をまたいで残るので、
# 存在だけを見る §9 の照合は**消し忘れた古いファイルで緑のまま通ってしまう**。
invisible(file.remove(list.files(OUT, "^t35_.*\\.csv$", full.names = TRUE)))

con <- file(file.path(OUT, "t35_log.txt"), open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)
fin <- function() { try(sink(), silent = TRUE); try(close(con), silent = TRUE) }
options(error = function() { fin(); quit(status = 1L, save = "no") })

# --------------------------- 事前に固定する ---------------------------------
CTRL  <- c("GSR_78", "APCP_78")
DELTA <- 3                      # 「HD35 を +3日」。T23・T34b と同じ本番値
NTOP  <- 5
# 零置換の delta。**3値を事前に固定する**（方針文書 §3.5・§5.1）。
#   日数は整数なので**検出限界は 1 日**である。CoDA の慣例 0.65×DL を真ん中に置き、
#   その上下を取る。**結果を見てから選ばない。**
DELTAS <- c(0.10, 0.65, 0.90)
DMAIN  <- 0.65
MB <- c("obs_mb_below_12", sprintf("obs_mb_%d_%d", seq(12, 30, 2), seq(14, 32, 2)),
        "obs_mb_32_33", "obs_mb_33_34", "obs_mb_34_35", "obs_mb_35_36",
        "obs_mb_36_38", "obs_mb_38plus")
MBL <- sub("^obs_mb_", "", MB)
COOL <- c("below_12", "12_14", "14_16", "16_18", "18_20", "20_22", "22_24")
HI35 <- c("35_36", "36_38", "38plus")
# 分割は**原則で事前に言える**：「>=35 を独立の部分として残し、涼しい側を順に粗くする」
PARTS <- list(
  `P2 7分割` = list(`<=20` = COOL[1:5], `20_24` = COOL[6:7], `24_28` = c("24_26","26_28"),
                    `28_32` = c("28_30","30_32"), `32_34` = c("32_33","33_34"),
                    `34_35` = "34_35", `>=35` = HI35),
  `P3 5分割` = list(`<=24` = COOL, `24_30` = c("24_26","26_28","28_30"),
                    `30_34` = c("30_32","32_33","33_34"), `34_35` = "34_35", `>=35` = HI35),
  `P4 4分割` = list(`<=24` = COOL, `24_30` = c("24_26","26_28","28_30"),
                    `30_35` = c("30_32","32_33","33_34","34_35"), `>=35` = HI35),
  `P5 3分割` = list(`<=30` = c(COOL, "24_26","26_28","28_30"),
                    `30_35` = c("30_32","32_33","33_34","34_35"), `>=35` = HI35))
# 本番は **P3** —— 「34_35 と >=35 を別々に残す最も粗い分割」。35℃の解像度を
# 保つという本稿の主題から**原則で決まる**（統計量で選んでいない）。
PMAIN <- "P3 5分割"

sv <- function(x, nm) {
  p <- file.path(OUT, paste0("t35_", nm, ".csv")); fwrite(x, p, bom = TRUE)
  cat(sprintf("  書き出し: %s\n", basename(p)))
}
pct <- function(x, k = 3) sprintf(paste0("%+.", k, "f%%"), 100 * x)

# =============================================================================
# 1. 標本と組成
# =============================================================================
cat(strrep("=", 78), "\n1. 標本と組成\n", strrep("=", 78), "\n", sep = "")
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CD, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d <- merge(d, fread(FR, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")
cs <- unique(d[, .(city_id, coast, forest)])
for (v in c("coast", "forest")) {
  mu <- mean(cs[[v]]); sg <- sd(cs[[v]]); set(d, j = v, value = (d[[v]] - mu) / sg)
}
vv <- c("log_yield", "obs_HD35", "obs_HD34", "obs_HD33", "obs_n_days", MB,
        "consol30", "coast", "forest", CTRL, "city_id", "year")
s <- d[complete.cases(d[, ..vv]), ..vv]
s[, gkey := as.character(year)]
keys <- sort(unique(s$gkey)); K <- length(keys)
N <- nrow(s); G <- uniqueN(s$city_id); K_FE <- G + K - 1
cl <- as.integer(factor(s$city_id)); fe <- s[, .(city_id, year)]
cat(sprintf("分析標本: %d 行 / %d 市町村 / %d 年（T34a・T34b と同一）\n", N, G, K))
lv <- character(0)
for (v in c("consol30", "coast", "forest")) for (k in keys[-1]) {
  n <- sprintf("L%s_%s", v, k)
  set(s, j = n, value = s[[v]] * as.integer(s$gkey == k)); lv <- c(lv, n)
}

agg <- function(pp) {
  M <- sapply(pp, function(g) rowSums(s[, paste0("obs_mb_", g), with = FALSE]))
  if (is.null(dim(M))) M <- matrix(M, nrow = N)
  colnames(M) <- names(pp); M
}
cat("\n検算1 各分割で sum_b m_b = n_days（組成が閉じること）\n")
cl1 <- rbindlist(lapply(names(PARTS), function(nm) {
  M <- agg(PARTS[[nm]])
  data.table(分割 = nm, 部分 = ncol(M), 最大差 = max(abs(rowSums(M) - s$obs_n_days)))
}))
print(cl1, row.names = FALSE)
stopifnot(all(cl1$最大差 == 0))
cat("  → **整数で厳密に閉じる**（S3 が `obs_mb_nan` を置いたため。T34b 検算1 と同じ）。\n")

# =============================================================================
# 2. 零率 —— ここで止まる。そして止まる理由は T34b の恒等式である
# =============================================================================
cat("\n", strrep("=", 78), "\n2. 検算2 零率の構造\n", strrep("=", 78), "\n", sep = "")
zt <- rbindlist(lapply(names(PARTS), function(nm) {
  M <- agg(PARTS[[nm]]); zr <- colMeans(M == 0)
  data.table(分割 = nm, 部分数 = ncol(M), 零を含む行 = mean(rowSums(M == 0) > 0),
             最大零率 = max(zr), 最大の部分 = names(which.max(zr)),
             `>=35の零率` = mean(M[, ">=35"] == 0))
}))
print(zt[, .(分割, 部分数, 零を含む行 = sprintf("%.1f%%", 100 * 零を含む行),
             最大零率 = sprintf("%.1f%%", 100 * 最大零率), 最大の部分,
             `>=35の零率` = sprintf("%.1f%%", 100 * `>=35の零率`))], row.names = FALSE)
# 17分割（素のビン）も参考に
M17 <- as.matrix(s[, ..MB]); colnames(M17) <- MBL
cat(sprintf("\n参考 17分割（素のビン）: 零を含む行 %.1f%%（**全行**）、最大零率 %.1f%%（%s）\n",
            100 * mean(rowSums(M17 == 0) > 0), 100 * max(colMeans(M17 == 0)),
            MBL[which.max(colMeans(M17 == 0))]))
cat("  → **素のビンでは全行が零を含む。組成として扱うには必ず束ねる必要がある。**\n")

cat("\n検算2b **部分の零率は閾値指標の零率そのものである**（T34b の恒等式の帰結）\n")
Mm <- agg(PARTS[[PMAIN]])
id1 <- all((Mm[, ">=35"] == 0) == (s$obs_HD35 == 0))
id2 <- all((rowSums(Mm[, c("34_35", ">=35")]) == 0) == (s$obs_HD34 == 0))
cat(sprintf("  (>=35 の部分 = 0) と (HD35 = 0) が全 %d 行で一致: %s（零率 %.1f%%）\n",
            N, id1, 100 * mean(s$obs_HD35 == 0)))
cat(sprintf("  (34_35 と >=35 の和 = 0) と (HD34 = 0) が一致   : %s（零率 %.1f%%）\n",
            id2, 100 * mean(s$obs_HD34 == 0)))
stopifnot(id1, id2)
cat("  → **HD35 = sum_{b>=35} m_b（T34b 検算1）なので、これは定理であって偶然ではない。**\n")
cat(sprintf("  → **>=35 を独立の部分として残す限り、零率は %.1f%% から下がらない** ——\n",
            100 * mean(agg(PARTS[[PMAIN]])[, ">=35"] == 0)))
cat("    涼しい側をいくら粗くしても（3分割にしても）変わらない。下げるには >=35 を\n")
cat("    下の部分に併合するしかなく、それは**本稿の主題である35℃の解像度を捨てる**。\n")
cat("  → **方針文書 §3.5「ここで止まる」の、日数軸での正確な形である。**\n")
sv(zt, "zero")

# =============================================================================
# 3. ilr の基底と零置換
# =============================================================================
cat("\n", strrep("=", 78), "\n3. ilr の基底と乗法的零置換\n", strrep("=", 78), "\n", sep = "")
# pivot coordinates。V は clr 空間の正規直交基底（D 行 × D-1 列、列和ゼロ）。
mkV <- function(D, rev = FALSE) {
  V <- matrix(0, D, D - 1)
  for (i in 1:(D - 1)) {
    V[i, i] <- sqrt((D - i) / (D - i + 1))
    V[(i + 1):D, i] <- -1 / sqrt((D - i) * (D - i + 1))
  }
  if (rev) V <- V[rev(seq_len(D)), , drop = FALSE]   # 別の SBP（成分順を逆に）
  V
}
Dm <- length(PARTS[[PMAIN]]); Vm <- mkV(Dm); Vr <- mkV(Dm, rev = TRUE)
cat(sprintf("検算3 V の正規直交性: max|V'V - I| = %.2e、列和 max|1'V| = %.2e\n",
            max(abs(crossprod(Vm) - diag(Dm - 1))), max(abs(colSums(Vm)))))
stopifnot(max(abs(crossprod(Vm) - diag(Dm - 1))) < 1e-12, max(abs(colSums(Vm))) < 1e-12)
cat("  列和がゼロ ＝ **clr 空間の、単体の接空間に入っている**（定数方向を含まない）。\n")

# 乗法的零置換。**合計 n_days を厳密に保つ**ので組成の閉じ方は壊れない。
repl <- function(M, delta) {
  Z <- M == 0; nz <- rowSums(Z); tot <- rowSums(M)
  out <- M * ((tot - nz * delta) / tot); out[Z] <- delta; out
}
cat(sprintf("\n零置換の delta（**3値事前固定**）: %s 日。本番 %.2f\n",
            paste(sprintf("%.2f", DELTAS), collapse = " / "), DMAIN))
cat("  日数は整数なので**検出限界は 1 日**。CoDA の慣例 0.65×DL を真ん中に置き上下を取った。\n")
cat("  **本パネルの零は検出限界以下の丸めゼロではなく真のゼロである**（`mb_36_38 = 0` は\n")
cat("  「その市町村年のどの日も 36℃に達しなかった」）。CoDA が想定する丸めゼロと同じ\n")
cat("  扱いでよいかは**それ自体が論点**である（方針文書 §3.5）。だから感度表にする。\n")
rp <- rbindlist(lapply(DELTAS, function(dd) {
  X <- repl(Mm, dd)
  data.table(delta = dd, 最小 = min(X), 合計の最大差 = max(abs(rowSums(X) - s$obs_n_days)),
             `>=35の平均シェア` = mean(X[, ">=35"] / rowSums(X)))
}))
print(rp[, .(delta, 最小, 合計の最大差 = sprintf("%.2e", 合計の最大差),
             `>=35の平均シェア` = sprintf("%.4f%%", 100 * `>=35の平均シェア`))], row.names = FALSE)
stopifnot(all(rp$最小 > 0), max(rp$合計の最大差) < 1e-9)

# =============================================================================
# 4. 当てはめ
# =============================================================================
cat("\n", strrep("=", 78), "\n4. 当てはめ（本番 ", PMAIN, "、delta = ", DMAIN, "）\n",
    strrep("=", 78), "\n", sep = "")
TAGS <- c("", "c", "k", "f"); TNAM <- c("主効果", "整備率", "海岸", "森林")
MULT <- list(rep(1, N), s$consol30, s$coast, s$forest)
# 組成 → ilr 座標 → 設計（列を s に書き込む）
mkz <- function(M, delta, V) {
  X <- repl(M, delta); W <- X / rowSums(X)
  clrw <- log(W) - rowMeans(log(W))
  list(Z = clrw %*% V, W = W)
}
setz <- function(Z) {
  p <- ncol(Z); nmz <- character(0)
  for (ti in seq_along(TAGS)) for (j in seq_len(p)) {
    n <- sprintf("Z%s_%d", TAGS[ti], j)
    set(s, j = n, value = Z[, j] * MULT[[ti]]); nmz <- c(nmz, n)
  }
  nmz
}
fitz <- function(M, delta, V) {
  zz <- mkz(M, delta, V); nmz <- setz(zz$Z)
  rhs <- c(nmz, lv, CTRL)
  allv <- unique(c("log_yield", rhs))
  MM <- as.matrix(demean(s[, ..allv], fe, tol = 1e-10, iter = 10000))
  Xt <- MM[, rhs, drop = FALSE]; Yt <- MM[, "log_yield"]
  q <- qr(Xt); kj <- ncol(Xt)
  stopifnot(q$rank == kj, identical(q$pivot, seq_len(kj)))
  b <- qr.coef(q, Yt); e <- qr.resid(q, Yt); Rinv <- chol2inv(qr.R(q))
  cc <- (N - 1) / (N - kj - K_FE) * G / (G - 1)
  Vv <- cc * Rinv %*% crossprod(rowsum(Xt * e, cl)) %*% Rinv
  dimnames(Vv) <- list(rhs, rhs)
  list(rhs = rhs, b = b, V = Vv, k = kj, se = setNames(sqrt(diag(Vv)), rhs),
       Z = zz$Z, W = zz$W, basis = V, p = ncol(zz$Z), rank = q$rank, ncol = ncol(Xt))
}
P <- fitz(Mm, DMAIN, Vm)
cat(sprintf("係数 %d 本（ilr 座標 %d × 修飾 %d ＋ 水準飽和 %d ＋ 統制 %d）、FE %d\n",
            P$k, P$p, length(TAGS), length(lv), length(CTRL), K_FE))
cat(sprintf("\n検算2c 設計の階数: 列 %d、階数 %d、pivot 恒等 TRUE\n", P$ncol, P$rank))
cat("  → **参照を落とさずに満階数である。**\n")
cat("    T34a・T34b では sum_b m_b = n_days が FE に吸収されてビン列の和がゼロになり、\n")
cat("    4ブロックとも1階数ずつ落ちて参照ビンによる正規化が要った。\n")
cat("  → **組成にすると「総量を増やす」向きがそもそも存在しないので、零空間が消える。**\n")
cat("    **T34a・T34b の「+3日 は識別されない」は、組成の言葉では\n")
cat("    「その estimand は組成の関数ではない」である。**\n")

MF <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                               paste(P$rhs, collapse = " + "))),
            s, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full"),
            warn = FALSE, notes = FALSE)
cat(sprintf("\n検算4 手組み 対 fixest: 係数 最大差 %.2e、se 最大差 %.2e\n",
            max(abs(P$b - coef(MF)[P$rhs])), max(abs(P$se - se(MF)[P$rhs]))))
stopifnot(max(abs(P$b - coef(MF)[P$rhs])) < 1e-10, max(abs(P$se - se(MF)[P$rhs])) < 1e-10)

# clr 係数関数（**ilr 基底の取り方に依らない不変量**）
clrb <- function(Q, tag) as.numeric(Q$basis %*% Q$b[sprintf("Z%s_%d", tag, seq_len(Q$p))])
# clr は b の固定線形変換なので se も V から出る（clr 同士は和がゼロで完全共線だが、
# 各成分の周辺 se は定義できる。**水準の解釈に使うのではなく、下の「何倍動く」が
# 有意な推定値の比なのかを判定するために出す。**）
clrse <- function(Q, tag) {
  idx <- sprintf("Z%s_%d", tag, seq_len(Q$p))
  sqrt(pmax(0, diag(Q$basis %*% Q$V[idx, idx] %*% t(Q$basis))))
}
PN <- names(PARTS[[PMAIN]])
cl4 <- data.table(部分 = PN)
for (ti in seq_along(TAGS)) {
  cl4[[TNAM[ti]]] <- clrb(P, TAGS[ti])
  cl4[[paste0("se_", TNAM[ti])]] <- clrse(P, TAGS[ti])
  cl4[[paste0("t_", TNAM[ti])]] <- clrb(P, TAGS[ti]) / clrse(P, TAGS[ti])
}
set(cl4, j = "平均シェア", value = colMeans(P$W))
cat("\nclr 係数関数（**基底に依らない**。シェアの対数比1単位あたり）\n")
print(cl4[, .(部分, 平均シェア = sprintf("%.2f%%", 100 * 平均シェア),
              主効果 = round(主効果, 6), t主 = round(t_主効果, 2),
              整備率 = round(整備率, 6), t整 = round(t_整備率, 2),
              海岸 = round(海岸, 6), 森林 = round(森林, 6))], row.names = FALSE)
cat(sprintf("  **有意な成分は 主効果 %d/%d・整備率 %d/%d（|t| > 1.96）。**\n",
            sum(abs(cl4$t_主効果) > 1.96), nrow(cl4),
            sum(abs(cl4$t_整備率) > 1.96), nrow(cl4)))
cat("  **clr は和がゼロになる**（検算: 主効果 ", sprintf("%.2e", sum(cl4$主効果)),
    "、整備率 ", sprintf("%.2e", sum(cl4$整備率)), "）\n", sep = "")
stopifnot(max(abs(c(sum(cl4$主効果), sum(cl4$整備率)))) < 1e-12)
sv(cl4, "clr")

# --- 検算5 ilr 基底の取り方に依らないこと -----------------------------------
cat("\n検算5 別の SBP（成分順を逆にした pivot 座標）で当てはめ直す\n")
PR <- fitz(Mm, DMAIN, Vr)
# clr(beta) = V %*% b_ilr は**基底の取り方そのものを打ち消す** —— 基底 PV では
# 係数が b_r に変わるが PV b_r = V b なので、clr は並べ直さずに一致するはずである。
# （初版は rev() で並べ直してしまい、自分自身の反転と比べて落ちた。）
bs <- rbindlist(lapply(seq_along(TAGS), function(ti) data.table(
  ブロック = TNAM[ti],
  clr差 = max(abs(clrb(P, TAGS[ti]) - clrb(PR, TAGS[ti]))))))
print(bs[, .(ブロック, clr差 = sprintf("%.2e", clr差))], row.names = FALSE)
stopifnot(max(bs$clr差) < 1e-9)
cat(sprintf("  当てはめの R^2 も一致: %.10f 対 %.10f\n", r2(MF, "r2"),
            r2(feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                                        paste(PR$rhs, collapse = " + "))),
                     s, cluster = ~city_id, fixef.rm = "none",
                     ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE), "r2")))
cat("  → **ilr 基底は正規直交回転なので張る空間が同じ。clr 係数と当てはめは不変である。**\n")
cat("    （個々の ilr 係数は基底に依存するので、本文では clr だけを報告する。）\n")
sv(bs, "basis")

# =============================================================================
# 5. 本体 —— 零置換の delta が閾値ダイヤルを置き換える
# =============================================================================
cat("\n", strrep("=", 78), "\n5. 本体: delta の感度\n", strrep("=", 78), "\n", sep = "")
dl <- rbindlist(lapply(DELTAS, function(dd) {
  Q <- fitz(Mm, dd, Vm)
  rbindlist(lapply(seq_along(TAGS), function(ti) data.table(
    delta = dd, ブロック = TNAM[ti], 部分 = PN, clr = clrb(Q, TAGS[ti]),
    se = clrse(Q, TAGS[ti]), t = clrb(Q, TAGS[ti]) / clrse(Q, TAGS[ti]))))
}))
wd <- dcast(dl, ブロック + 部分 ~ delta, value.var = "clr")
setnames(wd, as.character(DELTAS), sprintf("d%.2f", DELTAS))
wd[, 幅 := do.call(pmax, .SD) - do.call(pmin, .SD), .SDcols = sprintf("d%.2f", DELTAS)]
wd[, 符号反転 := (do.call(pmax, .SD) > 0) & (do.call(pmin, .SD) < 0),
   .SDcols = sprintf("d%.2f", DELTAS)]
cat("clr 係数が delta でどれだけ動くか（本番分割 ", PMAIN, "）\n", sep = "")
print(wd[ブロック %in% c("主効果", "整備率")], row.names = FALSE)
nf <- sum(wd$符号反転); nf2 <- sum(wd[ブロック %in% c("主効果", "整備率")]$符号反転)
cat(sprintf("\n**%d / %d の係数で符号が反転する**（主効果と整備率に限れば %d / %d）。\n",
            nf, nrow(wd), nf2, nrow(wd[ブロック %in% c("主効果", "整備率")])))
r35 <- wd[部分 == ">=35" & ブロック == "主効果"]
v35 <- unlist(r35[, sprintf("d%.2f", DELTAS), with = FALSE])
# **符号が一つでも反転すると max/min は意味を失う**（T34b 所見3 と同じ罠）。
stopifnot(all(v35 > 0) || all(v35 < 0))
cat(sprintf("`>=35` の主効果は %s → %s → %s と **%.1f 倍**動く。\n",
            sprintf("%+.5f", v35[1]), sprintf("%+.5f", v35[2]), sprintf("%+.5f", v35[3]),
            max(abs(v35)) / min(abs(v35))))
t35 <- dl[部分 == ">=35" & ブロック == "主効果"][order(delta)]
cat(sprintf("  $t$ = %s。\n", paste(sprintf("%.2f", t35$t), collapse = " / ")))
cat("  **倍率そのものは主張の根拠にしない** —— 比の分母（delta = 0.10）は $t$ ")
cat(sprintf("%.2f でゼロと区別できないので、7.0 という数字は不安定である（T34b 所見3 と同じ）。\n",
            t35$t[1]))
cat("  **根拠にするのはこちら：delta は『効果が検出されるかどうか』を変える。**\n")
cat(sprintf("    delta = %.2f では $t$ %.2f で**有意でない**が、%.2f では %.2f、%.2f では %.2f で\n",
            DELTAS[1], t35$t[1], DELTAS[2], t35$t[2], DELTAS[3], t35$t[3]))
cat("    **有意である**。零置換という、観測されない量についての仮定ひとつで、\n")
cat("    **`>=35` の効果が『ある』か『無い』かが入れ替わる。**\n")

# **符号反転がどのブロックで起きているかは、有意性と併せて読む必要がある。**
sg <- dl[, .(有意 = sum(abs(t) > 1.96), 本数 = .N), by = .(delta, ブロック)]
cat("\n各 delta での有意な clr 成分の数（|t| > 1.96）\n")
print(dcast(sg[ブロック %in% c("主効果", "整備率")], ブロック ~ delta,
            value.var = "有意")[, c("ブロック", as.character(DELTAS)), with = FALSE],
      row.names = FALSE)
flip <- wd[符号反転 == TRUE]
cat(sprintf("  **符号が反転する %d 本はすべて %s ブロックである。**\n",
            nrow(flip), paste(unique(flip$ブロック), collapse = "・")))
mitsig <- sg[ブロック == "整備率", sum(有意)]
cat(sprintf("  そして整備率ブロックの clr 成分は **3つの delta を通じて有意なものが %d 本**しかない。\n",
            mitsig))
if (mitsig == 0) {
  cat("  → **だから「符号が反転する」を見出しにしてはいけない** —— 反転しているのは\n")
  cat("    ゼロと区別できない推定値であり、**反転そのものは誤差の範囲の出来事である。**\n")
  cat("    見出しにできるのは**主効果の有意性が delta で入れ替わること**の方である。\n")
} else {
  cat("  → 有意な成分があるので、反転の読み方は t35_delta.csv で個別に確かめること。\n")
}
cat("\n> **閾値ダイヤル（35/34/33 で delta-hat が 4.36倍。T34b §0.5）を消すつもりが、\n")
cat(">   零置換の delta という別のダイヤルに取り替わっただけである。**\n")
cat("  しかも delta のダイヤルの方が性質が悪い —— 閾値は少なくとも**物理的な意味**が\n")
cat("  あり事前登録できるが、delta は**観測されない量についての仮定**であり、\n")
cat("  本パネルの零は丸めゼロではなく真のゼロなので、CoDA の慣例に根拠が無い。\n")
sv(dl, "delta")

# =============================================================================
# 6. 恒等式 —— 閉じない
# =============================================================================
cat("\n", strrep("=", 78), "\n6. 検算6 HD35 はシェアの張る空間に入るか\n",
    strrep("=", 78), "\n", sep = "")
Wm <- P$W
rs <- qr.resid(qr(cbind(1, Wm[, -ncol(Wm)])), s$obs_HD35)
rc <- qr.resid(qr(as.matrix(s[, ..MB])), s$obs_HD35)
cat(sprintf("HD35 をシェア %d 本（＋定数）に回帰した残差: 最大 %.4f 日、R^2 %.5f\n",
            ncol(Wm) - 1, max(abs(rs)), 1 - sum(rs^2) / sum((s$obs_HD35 - mean(s$obs_HD35))^2)))
cat(sprintf("（参考）日数ビン17本に回帰した残差（T34b 検算4）        : 最大 %.2e 日\n",
            max(abs(rc))))
stopifnot(max(abs(rs)) > 0.1, max(abs(rc)) < 1e-9)
cat("  → **シェアでは閉じない。** HD35 は日数なのでシェアの線形結合にならない\n")
cat("    （方針文書 §5.2）。T34b で閉じた軸を、組成にすると手放すことになる。\n")
cat("  → **ただし §3.1 の4項恒等式（汚染分解）は生きている** —— ilr は決定的な\n")
cat("    固定線形写像なので FWL がそのまま効くためである（方針文書 §0.4）。\n")
cat("    手放すのは**「報告 estimand をビン係数の加重和に書く」方の恒等式だけ**。\n")
sv(data.table(対象 = c("シェア", "日数ビン17本"),
              残差の最大 = c(max(abs(rs)), max(abs(rc)))), "identity")

# =============================================================================
# 7. theta_Q —— Q がモデルに内生的に入る
# =============================================================================
cat("\n", strrep("=", 78), "\n7. theta_Q（Q が内生的に入ること）\n",
    strrep("=", 78), "\n", sep = "")
hbar <- s[, .(m = mean(obs_HD35)), by = gkey]
top5 <- hbar[order(-m)][seq_len(NTOP), sort(gkey)]
QS <- list(Q_hist = rep(TRUE, N), Q_2010 = s$gkey == "2010", Q_top5 = s$gkey %in% top5)
# 向きは T34b と同じ日数の動かし方。部分に集約してから各行のシェアに効かせる。
dpart <- function(dv) sapply(PARTS[[PMAIN]], function(g) sum(dv[g]))
mkd <- function(to, from) { v <- setNames(numeric(length(MBL)), MBL)
  v[to] <- v[to] + DELTA; v[from] <- v[from] - DELTA; v }
QB <- sapply(QS, function(i) colMeans(s[i, ..MB])); rownames(QB) <- MBL
dw <- QB[, "Q_2010"] - QB[, "Q_hist"]; dw <- dw - sum(dw) / length(dw)
dw <- dw * (DELTA / sum(dw[HI35]))
DIRS <- list(
  list(lab = "D1 最頻ビンから",   d = mkd("35_36", "30_32")),
  list(lab = "D2 35の線を越える", d = mkd("35_36", "34_35")),
  list(lab = "D3 34の線を越える", d = mkd("34_35", "33_34")),
  list(lab = "D4 33の線を越える", d = mkd("33_34", "30_32")),
  list(lab = "D6 標本内の温暖化", d = dw))
# **分割の中で閉じる向きは、組成モデルには見えない。**
Xb <- repl(Mm, DMAIN)
inpart <- sapply(DIRS, function(z) max(abs(dpart(z$d))) < 1e-12)
cat("\n向きが分割に見えるか（部分どうしの移動か、部分の中で閉じるか）\n")
for (i in seq_along(DIRS))
  cat(sprintf("  %-18s 部分間の移動 %s %s\n", DIRS[[i]]$lab,
              paste(sprintf("%+.2f", dpart(DIRS[[i]]$d)), collapse = " "),
              if (inpart[i]) "← **分割の中で閉じる ＝ 組成モデルには見えない**" else ""))
cat("  → **D4（`30_32` → `33_34`）は本番分割 P3 の `30_34` の中で閉じるので、\n")
cat("    組成モデルは「何も起きていない」と言う。** T34b で HD35 が D3・D4 を\n")
cat("    「変化なし」と採点したのと同じことが、**今度は分割の側で起きる** ——\n")
cat("    しかも零を抑えるために粗くするほど、見えない向きが増える。\n")

# --- 7.1 加法シナリオ（「+3日」。T34b と同じ向き）---------------------------
# theta_Q = E_Q[ m(ilr(w + dp/n)) - m(ilr(w)) ]。**行ごとに ilr を取り直す**。
# z は w について非線形なので出発点が効く —— ここが T34b との違い。
# ただし **w + dp/n が単体から出る行は落とさざるを得ない**ので、実行率を必ず併記する。
dzmat <- function(z, rows) {
  dp <- dpart(z$d); X2 <- Xb + rep(dp, each = N)
  ok <- rows & (apply(X2, 1, min) > 0)
  if (!any(ok)) return(NULL)
  W1 <- Xb[ok, , drop = FALSE] / rowSums(Xb[ok, , drop = FALSE])
  W2 <- X2[ok, , drop = FALSE] / rowSums(X2[ok, , drop = FALSE])
  list(dz = ((log(W2) - rowMeans(log(W2))) - (log(W1) - rowMeans(log(W1)))) %*% Vm,
       ok = ok)
}
avec <- function(dz, ok) {
  a <- setNames(numeric(P$k), P$rhs)
  for (ti in seq_along(TAGS)) for (j in seq_len(P$p))
    a[sprintf("Z%s_%d", TAGS[ti], j)] <- mean(dz[, j] * MULT[[ti]][ok])
  a
}
# **修飾子の平均を固定した版。** theta_Q が Q で動く経路は2つある ——
#   (i) 修飾子の平均（consol30 等）が Q で違う …… T34a・T34b にもある経路
#   (ii) Delta z が出発点の分布 w で違う ………… 組成版で新しく出る経路（非線形性）
# (ii) だけを取り出すには、修飾子の平均を参照集合の値に固定して Delta z だけを
# Q で動かす。**この差が有意なら、Q 依存は非線形性から来ていると言える。**
# **注意：これは共分散項 Cov_Q(Delta z, 修飾子) も一緒に落とす。** 点推定の比較には
# 使えるが、**se を素の版と比べてはいけない**（推定量そのものが違う）。
avecFix <- function(dz, ok, okref) {
  stopifnot(sum(ok) == nrow(dz))   # dz は dzmat で ok に絞り済み（契約の明示）
  a <- setNames(numeric(P$k), P$rhs)
  for (ti in seq_along(TAGS)) {
    mbar <- mean(MULT[[ti]][okref])
    for (j in seq_len(P$p))
      a[sprintf("Z%s_%d", TAGS[ti], j)] <- mean(dz[, j]) * mbar
  }
  a
}
thFrom <- function(dz, ok, denom) {
  a <- avec(dz, ok)
  th <- sum(a * P$b); v <- as.numeric(t(a) %*% P$V %*% a)
  data.table(theta = th, se = sqrt(v), t = if (v > 0) th / sqrt(v) else NA_real_,
             実行率 = sum(ok) / denom)
}
# theta_{Q} - theta_{Q'} は a の差についての同じ線形汎関数なので、同じ V で検定できる。
gapQ <- function(z, q1, q2, rows, fix = FALSE) {
  r1 <- dzmat(z, QS[[q1]] & rows); r2 <- dzmat(z, QS[[q2]] & rows)
  if (is.null(r1) || is.null(r2)) return(NULL)
  aa <- if (fix) avecFix(r1$dz, r1$ok, r1$ok) - avecFix(r2$dz, r2$ok, r1$ok)
        else      avec(r1$dz, r1$ok) - avec(r2$dz, r2$ok)
  g <- sum(aa * P$b); v <- as.numeric(t(aa) %*% P$V %*% aa)
  # **df は2通り報告する。** V は全 G = 209 クラスタで組むので fixest の慣例は G-1
  # （S3 §6.2 所見1。T34b も 208 を使った）。しかし**この対比が載っているのは第2群の
  # クラスタだけ**（Q_2010 なら 83）なので、漸近が効いているクラスタ数はずっと少ない。
  # **結論が df の慣例に依らないことを示すため、両方出す。**
  G2 <- uniqueN(cl[r2$ok]); tv <- g / sqrt(v)
  data.table(向き = z$lab, 対 = sprintf("%s - %s", q1, q2),
             n1 = sum(r1$ok), n2 = sum(r2$ok), G2 = G2,
             差 = g, se = sqrt(v), t = tv,
             p = 2 * pt(-abs(tv), G - 1),          # df = G-1 = 208（fixest の慣例）
             p保守 = 2 * pt(-abs(tv), G2 - 1))     # df = 第2群のクラスタ数 - 1
}
feasall <- Reduce(`&`, lapply(DIRS[!inpart], function(z) {
  dp <- dpart(z$d); apply(Xb + rep(dp, each = N), 1, min) > 0 }))
cat(sprintf("\n7.1 加法シナリオ（分割に見える %d 本。全向きで実行可能な行は %d / %d ＝ %.1f%%）\n",
            sum(!inpart), sum(feasall), N, 100 * mean(feasall)))
TH <- rbindlist(lapply(names(QS), function(qn) rbindlist(lapply(DIRS, function(z) {
  r <- dzmat(z, QS[[qn]]); if (is.null(r)) return(NULL)
  cbind(Q = qn, 向き = z$lab, 集合 = "各向きの実行可能行",
        thFrom(r$dz, r$ok, sum(QS[[qn]])))
}))))
THc <- rbindlist(lapply(names(QS), function(qn) rbindlist(lapply(DIRS[!inpart], function(z) {
  r <- dzmat(z, QS[[qn]] & feasall); if (is.null(r)) return(NULL)
  cbind(Q = qn, 向き = z$lab, 集合 = "共通の実行可能行",
        thFrom(r$dz, r$ok, sum(QS[[qn]] & feasall)))
}))))
print(rbind(TH, THc)[, .(Q, 向き, 集合, theta = pct(theta), se = pct(se),
                         t = round(t, 2), 実行率 = sprintf("%.1f%%", 100 * 実行率))],
      row.names = FALSE)
cat("  「各向きの実行可能行」= その向きだけで判定（向きどうしが別の行で計算される）\n")
cat("  「共通の実行可能行」  = 全向きで実行可能な行にそろえる（向きどうしが比較できる）\n")

# --- 7.2 Q 依存は本物か、実行可能集合の入れ替わりか -------------------------
cat("\n7.2 **Q 依存は本物か、それとも実行可能集合が入れ替わっているだけか**\n")
qd <- dcast(rbind(TH, THc), 向き + 集合 ~ Q, value.var = "theta")
qd[, `Q幅` := do.call(pmax, .SD) - do.call(pmin, .SD), .SDcols = names(QS)]
fr <- dcast(rbind(TH, THc), 向き + 集合 ~ Q, value.var = "実行率")
# （初版はここで qd の theta 列から「実行率の幅」を作って直後に消していた。
#   値は実行率ではなく theta の幅で、名前と中身が食い違う罠だったので削除した。）
qd <- merge(qd, fr[, .(向き, 集合, 実行率幅 = do.call(pmax, .SD) - do.call(pmin, .SD)),
                   .SDcols = names(QS)], by = c("向き", "集合"))
print(qd[, .(向き, 集合, Q_hist = pct(Q_hist), Q_2010 = pct(Q_2010),
             Q_top5 = pct(Q_top5), Q幅 = pct(Q幅),
             実行率幅 = sprintf("%.1fpp", 100 * 実行率幅))], row.names = FALSE)
T34B <- file.path(OUT, "t34b_theta.csv")
stopifnot(file.exists(T34B))      # 直書きしない。T34b の出力から読む
tb <- fread(T34B, encoding = "UTF-8")
tbq <- dcast(tb[保存 == TRUE], 向き ~ Q, value.var = "theta")
tbq[, T34b幅 := do.call(pmax, .SD) - do.call(pmin, .SD), .SDcols = names(QS)]
cat(sprintf("  T34b（日数ビン・線形）では theta は Q をほとんど区別しなかった —— D1 で\n"))
cat(sprintf("  Q_hist %s 対 Q_2010 %s（**差 %.3fpp**）。違いは修飾子の平均だけだった。\n",
            pct(tbq[向き == "D1 最頻ビンから"]$Q_hist),
            pct(tbq[向き == "D1 最頻ビンから"]$Q_2010),
            100 * tbq[向き == "D1 最頻ビンから"]$T34b幅))
cmp <- merge(qd[集合 == "共通の実行可能行", .(向き, T35幅 = Q幅)],
             tbq[, .(向き, T34b幅)], by = "向き")
cmp[, 倍率 := T35幅 / T34b幅]
cat("\n  向きごとの Q 幅（共通集合の T35 対 T34b）\n")
print(cmp[, .(向き, T34b幅 = pct(T34b幅), T35幅 = pct(T35幅), 倍率 = round(倍率, 1))],
      row.names = FALSE)
cat(sprintf("  → **共通の行にそろえても T35 の Q 幅は T34b の %.1f〜%.1f倍である。**\n",
            min(cmp$倍率), max(cmp$倍率)))
cat("  ただし**実行率も Q で動く**ので、各向きの実行可能行で測った Q 幅には\n")
cat("  **集合の入れ替わりが混ざっている**。共通集合にそろえた行を本文の根拠にする。\n")

# --- 7.2b 幅が大きいだけでは足りない。**差そのものを検定する**（検算8）------
cat("\n検算8 **Q の差は有意か**（幅が se より小さければ『Q が効く』とは言えない）\n")
gq <- rbindlist(lapply(DIRS[!inpart], function(z) rbindlist(list(
  gapQ(z, "Q_hist", "Q_2010", feasall), gapQ(z, "Q_hist", "Q_top5", feasall)))))
print(gq[, .(向き, 対, n1, n2, `第2群の市町村数` = G2, 差 = pct(差), se = pct(se),
             t = round(t, 2), `p(df=208)` = sprintf("%.4f", p),
             `p(df=G2-1)` = sprintf("%.4f", p保守))], row.names = FALSE)
cat("  **df を2通り出した。** V は全 209 クラスタで組むので fixest の慣例は G-1 = 208\n")
cat("  （S3 §6.2 所見1。T34b も 208）。しかし**この対比が載っているのは第2群のクラスタ\n")
cat("  だけ**なので、保守的に第2群のクラスタ数-1 でも出した。**結論は変わらない。**\n")
cat("  なお $Q_{2010}$・$Q_\\text{top5}$ は $Q_\\text{hist}$ の**部分集合**なので、\n")
cat("  2つの平均は独立ではない（差の se は同じ V から正しく出る）。\n")
nsig <- sum(gq$p < 0.05); nsig2 <- sum(gq$p保守 < 0.05)
cat(sprintf("\n  **%d / %d の対で p < 0.05**（最小 p = %.2e、%s %s）。\n",
            nsig, nrow(gq), min(gq$p), gq[which.min(p)]$向き, gq[which.min(p)]$対))
cat(sprintf("  **保守的な df（第2群のクラスタ数-1）でも %d / %d で p < 0.05**（最小 %.2e）。\n",
            nsig2, nrow(gq), min(gq$p保守)))
stopifnot(nsig > 0)   # 落ちたら narrative を書き直すこと
cat("  → **theta_Q の Q 依存は推定誤差では説明できない。** T34a・T34b では\n")
cat("    theta は Q をほとんど区別せず、違いは修飾子の平均だけだった。\n")
cat("    **組成にすると、出発点の分布そのものが効くようになる。**\n")
cat("  → **T23・T32 の「報告式は Q を区別できない」に対する構成的な対である。**\n")
cat("    これは T34b までに取れていない、T35 で初めて取れた**肯定的な結果**である。\n")
cat(sprintf("\n  ただし**標本が小さい** —— 共通集合 %d 行のうち Q_2010 は %d 行（%d 市町村）。\n",
            sum(feasall), gq[対 == "Q_hist - Q_2010"][1]$n2,
            gq[対 == "Q_hist - Q_2010"][1]$G2))
cat("  市町村クラスタあたり1観測なので、クラスタ頑健 se は G での漸近に依っている。\n")

# --- 7.2c **Q 依存は非線形性から来ているのか、修飾子の平均の差からか**（検算9）--
cat("\n検算9 **修飾子の平均を Q_hist の値に固定して、Delta z だけを Q で動かす**\n")
cat("  theta_Q が Q で動く経路は2つある —— (i) 修飾子の平均が Q で違う（T34a・T34b にも\n")
cat("  ある経路）、(ii) Delta z が出発点の分布で違う（**組成版で新しく出る非線形性**）。\n")
cat("  (i) を潰して (ii) だけを残した差が下表である。\n")
gf <- rbindlist(lapply(DIRS[!inpart], function(z) rbindlist(list(
  gapQ(z, "Q_hist", "Q_2010", feasall, fix = TRUE),
  gapQ(z, "Q_hist", "Q_top5", feasall, fix = TRUE)))))
gb <- merge(gq[, .(向き, 対, 素の差 = 差, 素のp = p)],
            gf[, .(向き, 対, 固定の差 = 差, 固定se = se, 固定t = t, 固定p = p,
                   固定p保守 = p保守)],
            by = c("向き", "対"))
print(gb[, .(向き, 対, 素の差 = pct(素の差), 素のp = sprintf("%.4f", 素のp),
             固定の差 = pct(固定の差), 固定se = pct(固定se), 固定t = round(固定t, 2),
             固定p = sprintf("%.4f", 固定p))], row.names = FALSE)
nf2 <- sum(gb$固定p < 0.05); nf2c <- sum(gb$固定p保守 < 0.05)
cat(sprintf("\n  **固定版でも %d / %d の対で p < 0.05**（最小 %.2e）。\n",
            nf2, nrow(gb), min(gb$固定p)))
cat(sprintf("  **保守的な df でも %d / %d で p < 0.05**（最小 %.2e）。\n",
            nf2c, nrow(gb), min(gb$固定p保守)))
if (nf2 > 0) {
  cat("  → **修飾子の平均を揃えても差は残る。Q 依存は非線形性から来ている。**\n")
  cat("    これが T35 の肯定的な結果の、T35 だけで閉じた根拠である —— T34b との\n")
  cat("    倍率比較（§7.2）は**行集合が違う**（T34b は各 Q の全行、T35 は共通集合の\n")
  cat(sprintf("    %.1f%%）ので**参考値にとどまる**。本文の根拠はこちらを使う。\n",
              100 * mean(feasall)))
} else {
  cat("  → **修飾子の平均を揃えると差が消える。** つまり Q 依存は非線形性ではなく\n")
  cat("    修飾子の平均の差から来ており、**T34a・T34b と同じ経路である。**\n")
  cat("    **「組成にすると Q が内生的に入る」とは書けない。**\n")
}
sv(gq, "qgap"); sv(gb, "qgapfix")

# --- 7.3 Aitchison 摂動では Q 依存が消える（検算7）--------------------------
cat("\n7.3 検算7 Aitchison 摂動シナリオ（**つねに単体の中に留まる**）\n")
W0 <- Xb / rowSums(Xb)
pA <- colMeans(agg(PARTS[[PMAIN]])[QS$Q_2010, , drop = FALSE]) /
      colMeans(agg(PARTS[[PMAIN]])[QS$Q_hist,  , drop = FALSE])
pA <- pA / sum(pA)
cat(sprintf("  摂動 p（Q_2010 / Q_hist を閉じたもの。事前登録済みの Q だけから作る）:\n    %s\n",
            paste(sprintf("%s %.4f", PN, pA), collapse = "  ")))
Wp <- W0 * rep(pA, each = N); Wp <- Wp / rowSums(Wp)
clrp <- log(pA) - mean(log(pA))
dzA <- (log(Wp) - rowMeans(log(Wp))) - (log(W0) - rowMeans(log(W0)))
cat(sprintf("  **clr(w (+) p) - clr(w) = clr(p) が行によらず一定**: 最大差 %.2e\n",
            max(abs(dzA - rep(clrp, each = N)))))
stopifnot(max(abs(dzA - rep(clrp, each = N))) < 1e-12, all(Wp > 0))
thA <- rbindlist(lapply(names(QS), function(qn) {
  dz <- (dzA %*% Vm)[QS[[qn]], , drop = FALSE]
  cbind(Q = qn, thFrom(dz, QS[[qn]], sum(QS[[qn]])))
}))
print(thA[, .(Q, theta = pct(theta), se = pct(se), t = round(t, 2),
              実行率 = sprintf("%.1f%%", 100 * 実行率))], row.names = FALSE)
cat(sprintf("  Q 幅 %s —— **修飾子の平均の差しか残らない。**\n",
            pct(max(thA$theta) - min(thA$theta))))
cat("\n> **方針文書 §5.1 の『シナリオが単体上の摂動になり Q がモデルに内生的に入る』は、\n")
cat(">   **摂動シナリオでは成り立たない。** clr が摂動について厳密に加法的なので、\n")
cat(">   theta はふたたび固定ウェイトの線形汎関数になり、T34b と同じ縮退に戻る。**\n")
cat("  Q が効くのは**加法シナリオ（「+3日」のような物理的な動かし方）の方だけ**で、\n")
cat(sprintf("  そちらは**単体から出る行を落とさざるを得ない**（実行率 %.1f〜%.1f%%）。\n",
            100 * min(TH$実行率), 100 * max(TH$実行率)))
cat("  → **「Q が内生的に入る」と「シナリオが単体上の摂動になる」は両立しない。**\n")
sv(rbind(TH, THc), "theta"); sv(qd, "qdep")
sv(cbind(シナリオ = "Aitchison摂動", thA), "perturb"); sv(cmp, "vs34b")

# =============================================================================
# 8. 分割の解像度と零率のトレードオフ
# =============================================================================
cat("\n", strrep("=", 78), "\n8. 解像度と零率のトレードオフ\n", strrep("=", 78), "\n", sep = "")
tr <- rbindlist(lapply(names(PARTS), function(nm) {
  M <- agg(PARTS[[nm]]); Dj <- ncol(M)
  r <- rbindlist(lapply(DELTAS, function(dd) {
    Q <- fitz(M, dd, mkV(Dj))
    data.table(delta = dd, i35 = which(names(PARTS[[nm]]) == ">=35"),
               clr35 = clrb(Q, "")[which(names(PARTS[[nm]]) == ">=35")],
               clr35c = clrb(Q, "c")[which(names(PARTS[[nm]]) == ">=35")])
  }))
  data.table(分割 = nm, 部分数 = Dj, 零を含む行 = mean(rowSums(M == 0) > 0),
             `>=35零率` = mean(M[, ">=35"] == 0),
             `>=35主効果の幅` = max(r$clr35) - min(r$clr35),
             `>=35緩和の幅` = max(r$clr35c) - min(r$clr35c),
             主効果符号反転 = max(r$clr35) > 0 & min(r$clr35) < 0,
             緩和符号反転 = max(r$clr35c) > 0 & min(r$clr35c) < 0)
}))
print(tr[, .(分割, 部分数, 零を含む行 = sprintf("%.1f%%", 100 * 零を含む行),
             `>=35零率` = sprintf("%.1f%%", 100 * `>=35零率`),
             `>=35主効果の幅` = round(`>=35主効果の幅`, 6),
             `>=35緩和の幅` = round(`>=35緩和の幅`, 6),
             主効果符号反転, 緩和符号反転)], row.names = FALSE)
stopifnot(length(unique(round(tr$`>=35零率`, 12))) == 1)   # 定理：分割に依らない
cat(sprintf("\n  **`>=35` の零率はどの分割でも %.1f%% で動かない**（検算2b の定理）。\n",
            100 * tr$`>=35零率`[1]))
cat("  涼しい側を粗くしても delta の感度は消えない。\n")
sv(tr, "tradeoff")
sv(cl1, "parts")
sv(data.table(列 = P$ncol, 階数 = P$rank, 参照を落としたか = FALSE), "rank")

# =============================================================================
# 9. 出力
# =============================================================================
cat("\n", strrep("=", 78), "\n9. 出力\n", strrep("=", 78), "\n", sep = "")
OUTS <- c("t35_parts", "t35_zero", "t35_rank", "t35_clr", "t35_basis", "t35_delta",
          "t35_perturb", "t35_vs34b", "t35_qgap", "t35_qgapfix",
          "t35_identity", "t35_theta", "t35_qdep", "t35_tradeoff")
have <- sort(sub("\\.csv$", "", grep("^t35_.*\\.csv$", list.files(OUT), value = TRUE)))
miss <- setdiff(OUTS, have); extra <- setdiff(have, OUTS)
cat(sprintf("一覧 %d 本: %s\n", length(OUTS), paste(sort(OUTS), collapse = ", ")))
if (!length(miss) && !length(extra)) cat("一覧と実際の出力が一致\n") else {
  if (length(miss))  cat(sprintf("**不一致: 出ていない: %s**\n", paste(miss, collapse = ", ")))
  if (length(extra)) cat(sprintf("**不一致: 一覧に無い: %s**\n", paste(extra, collapse = ", ")))
}
fin()
