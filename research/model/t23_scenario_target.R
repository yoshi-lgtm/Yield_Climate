# =============================================================================
# T23. シナリオ型 target theta_Q(Delta) —— 高温リスク評価はどれだけ変わるか
# =============================================================================
#
# 問い（261004_goals_and_todo.md T23、261102_outline.md §6.2.5。RQ4）
# -------------------------------------------------------------------
#   theta_Q(Delta) = E_Q[ m(h+Delta, c, X) - m(h, c, X) ]
#
#   m は所与のスペックの E[ln y | .]、Q は (h,c,X) 上の経験分布。本番は Delta = 3 日。
#
# T21 は target を係数の加重平均 theta = sum_t a_t delta_t として立てたが、a_t は
# 研究者が選んだ重みでしかなく経済的な意味を持たない。**シナリオで定義すれば
# 「どの母集団について高温リスクを問うか」(Q) と「どれだけ暑くなるか」(Delta) の
# 選択になり、どちらも経済的な問いとして正当化できる。**
#
# 同じシナリオを4つのスペックに通し、ギャップを2つの誤りに加法分解する。
#
#   (theta_pool - theta_dose) = (theta_pool - theta_year)  … 集約の誤り（RQ3）
#                             + (theta_year - theta_dose)  … 関数形の誤り（RQ1）
#
# これは Keane & Neal (2020) §5 の設計そのものである（彼らは FE-OLS の定数 KDD
# 係数 -0.0052 と適応版 -0.0158 + 0.0022*ln(KDD) を同じ気候シナリオに通す）。
#
# なぜ追加の推定が要らないか
# --------------------------
# モデルがパラメータについて線形で Q が経験分布なら、theta は**係数の固定ウェイト
# 線形結合** a'beta である（+Delta で観測が用量ビンを跨いでも、変わるのは指示関数の
# 重みだけ）。したがって点推定は a'beta_hat、分散は a'V a。delta method も
# bootstrap も要らない。水準項・コントロール・FE は h を含まないので**差で消える**
# —— a はヒートのスロープ係数にしか乗らない。
#
# **ただし「差」の区間には注意が要る**（outline §6.2.5.2 の記述を訂正する）
# ------------------------------------------------------------------------
# 各 theta_j は**自分のスペックの** VCV から区間を持つ。しかし集約の誤り・関数形の
# 誤り・総誤差は**別々の回帰の theta の差**なので、単一の VCV では区間が出ない。
# 本スクリプトは4スペックの**影響関数を積み上げて**同時共分散を作る：
#
#   u_{g,j} = a_j' (Xt_j'Xt_j)^{-1} sum_{i in g} Xt_{j,i} e_{j,i}
#   Cov(theta_j, theta_k) = sqrt(ssc_j ssc_k) * sum_g u_{g,j} u_{g,k}
#
# 対角は fixest のクラスター VCV と一致する（検算あり）。**新しい推定量ではなく、
# 4つの OLS 汎関数のクラスター頑健共分散である。**
#
# 事前に固定したもの（t も delta_hat も見ていない。§5.2・T18 §1・T21 §2.4 と同じ規律）
#   Delta : 1 / 3 / 6 日（本番 3）
#   Q     : Q_hist（全標本）/ Q_2010（2010年断面）/ Q_top5（年平均 HD35 上位5年）
#   用量ビン : 0 / 1-2 / 3-5 / 6-10 / 11+（T22 で事前固定したものをそのまま）
#
# 書いてはいけないこと（記録 doc §5.2 と outline §10）
#   - 気候予測として提示しない。+Delta は様式化された一律シフトで projection ではない
#   - 窓を固定しているので登熟期の前倒し（出穂 -3.64日/℃）を捉えていない
#   - Q を将来気候に差し替えるのは修論（そのとき Q は推定対象になり分散が増える）
#
# 実行は**リポジトリルート**から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t23_scenario_target.R
# =============================================================================

suppressPackageStartupMessages({
  library(fixest); library(data.table)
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
DELTAS <- c(1, 3, 6)            # 事前固定。本番は 3
DMAIN  <- 3
NTOP   <- 5                     # Q_top5 の本数（T21 と同じ）
BRK <- c(-1, 0, 2, 5, 10, Inf)  # T22 と同一。統計量で動かさない
BLAB <- c("b0", "b1_2", "b3_5", "b6_10", "b11p")

sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }
pct <- function(x, k = 3) sprintf(paste0("%+.", k, "f%%"), 100 * x)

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

# 年別水準項（consol30・coast・forest × 年。基準年は 2000）
lv <- character(0)
for (v in c("consol30", "coast", "forest")) for (k in keys[-1]) {
  n <- sprintf("L%s_%s", v, k); set(s, j = n, value = s[[v]] * as.integer(s$gkey == k)); lv <- c(lv, n)
}
# 年飽和スロープ（生の空間で作る。T26 の教訓：非中心化の前に交差させる）
satnm <- function(v) paste0("S_", v, "_", keys)
for (v in c("h", "D", "G", "F_")) for (j in seq_len(K))
  set(s, j = paste0("S_", v, "_", keys[j]), value = s[[v]] * as.integer(s$gkey == keys[j]))
# 用量ビン（水準シフト版。参照 = b0）
s[, hb := cut(h, breaks = BRK, labels = BLAB)]
BNZ <- BLAB[-1]
binnm <- function(tag) paste0("B", tag, "_", BNZ)
MULT <- list(rep(1, N), s$consol30, s$coast, s$forest)
TAGS <- c("", "c", "k", "f")
for (ti in seq_along(TAGS)) for (b in BNZ)
  set(s, j = paste0("B", TAGS[ti], "_", b),
      value = MULT[[ti]] * as.integer(as.character(s$hb) == b))

cat(sprintf("標本 %d行 / %d市町村 / %d年。HD35 平均 %.3f 日、中央値 %.0f、ゼロ率 %.1f%%\n",
            N, G, K, mean(s$h), median(s$h), 100 * mean(s$h == 0)))

# =============================================================================
# 2. 4スペック
# =============================================================================
ffe <- function(r) as.formula(sprintf("log_yield ~ %s | city_id + year",
                                      paste(r, collapse = " + ")))
R_pool <- c("h", "D", "G", "F_", lv, CTRL)
R_year <- c(satnm("h"), satnm("D"), satnm("G"), satnm("F_"), lv, CTRL)
R_quad <- c("h", "h2", "D", "D2", "G", "G2", "F_", "F2", lv, CTRL)
R_bin  <- c(binnm(""), binnm("c"), binnm("k"), binnm("f"), lv, CTRL)
RSET <- list(pool = R_pool, year = R_year, bin = R_bin, quad = R_quad)
NMS <- c(pool = "(1) 線形プール", year = "(2) 年飽和・h線形【本番R3】",
         bin  = "(3a) 用量ビン", quad = "(3b) 二次")

MOD <- lapply(RSET, function(r) feols(ffe(r), s, cluster = ~city_id,
                                      fixef.rm = "none", ssc = ssc(K.fixef = "full"),
                                      warn = FALSE, notes = FALSE))
cat("\n=== 4スペックの当てはめ（参照用の係数）===\n")
cat(sprintf("(1) 線形プール   : h %+.7f (t %+.2f)、D %+.7f (t %+.2f)\n",
            coef(MOD$pool)["h"], coef(MOD$pool)["h"] / se(MOD$pool)["h"],
            coef(MOD$pool)["D"], coef(MOD$pool)["D"] / se(MOD$pool)["D"]))
cat(sprintf("(3b) 二次        : h %+.7f、h2 %+.7f、D %+.7f、D2 %+.7f (t %+.2f)\n",
            coef(MOD$quad)["h"], coef(MOD$quad)["h2"],
            coef(MOD$quad)["D"], coef(MOD$quad)["D2"],
            coef(MOD$quad)["D2"] / se(MOD$quad)["D2"]))
cat("(3a) 用量ビン（参照 b0 = 0日）：\n")
bt <- rbindlist(lapply(BNZ, function(b) data.table(
  bin = b, n = sum(as.character(s$hb) == b), mean_h = mean(s$h[as.character(s$hb) == b]),
  主効果 = coef(MOD$bin)[paste0("B_", b)],
  主効果_t = coef(MOD$bin)[paste0("B_", b)] / se(MOD$bin)[paste0("B_", b)],
  整備率交差 = coef(MOD$bin)[paste0("Bc_", b)],
  整備率_t = coef(MOD$bin)[paste0("Bc_", b)] / se(MOD$bin)[paste0("Bc_", b)])))
print(bt[, .(bin, n, mean_h = round(mean_h, 2), 主効果 = round(主効果, 6),
             主効果_t = round(主効果_t, 2), 整備率交差 = round(整備率交差, 6),
             整備率_t = round(整備率_t, 2))], row.names = FALSE)

# =============================================================================
# 3. 非中心化した設計行列と、影響関数の素材
# =============================================================================
allv <- unique(c("log_yield", unlist(RSET)))
MM <- as.matrix(demean(s[, ..allv], s[, .(city_id, year)], tol = 1e-10, iter = 10000))
Yt <- MM[, "log_yield"]
cl <- as.integer(factor(s$city_id))

SP <- lapply(names(RSET), function(j) {
  Xt <- MM[, RSET[[j]], drop = FALSE]
  q  <- qr(Xt); b <- qr.coef(q, Yt); e <- qr.resid(q, Yt)
  kj <- ncol(Xt)
  # qr.coef / qr.resid は pivot を見るが **qr.R は見ない**。pivot が恒等でなければ
  # chol2inv(qr.R(q)) は (X'X)^{-1} の行と列が入れ替わったものになり、以降の
  # すべての分散が狂う。落ちる方がよいので明示的に止める（BRK を変えて疎なビンが
  # 出ると踏む可能性がある）。2026年11月28日の `/code-review` 所見11。
  stopifnot(q$rank == kj, identical(q$pivot, seq_len(kj)))
  ssc <- (N - 1) / (N - kj - K_FE) * G / (G - 1)
  # S_g = sum_{i in g} Xt_i e_i  （クラスターごとのスコア）
  Sg <- rowsum(Xt * e, cl)
  list(nm = NMS[[j]], X = Xt, b = b, e = e, k = kj, ssc = ssc,
       Rinv = chol2inv(qr.R(q)), Sg = Sg)
})
names(SP) <- names(RSET)

# --- 検算1：手組みの係数とクラスター se が fixest と一致するか ---------------
cat("\n", strrep("=", 78), "\n検算1：手組みの設計行列が fixest を再現するか\n",
    strrep("=", 78), "\n", sep = "")
qf <- function(j, a) {                    # a' V_j a （クラスター、ssc 込み）
  z <- drop(SP[[j]]$Rinv %*% a)
  SP[[j]]$ssc * sum((SP[[j]]$Sg %*% z)^2)
}
chk1 <- rbindlist(lapply(list(c("pool", "D"), c("pool", "h"), c("quad", "D2"),
                              c("bin", "B_b11p"), c("year", "S_D_2010")), function(z) {
  j <- z[1]; v <- z[2]
  a <- as.numeric(RSET[[j]] == v); stopifnot(sum(a) == 1)
  data.table(スペック = j, 係数 = v, 手組み = sum(a * SP[[j]]$b),
             fixest = unname(coef(MOD[[j]])[v]),
             手組みse = sqrt(qf(j, a)), fixestse = unname(se(MOD[[j]])[v]))
}))
chk1[, `:=`(誤差_b = abs(手組み - fixest) / abs(fixest),
            誤差_se = abs(手組みse - fixestse) / fixestse)]
print(chk1[, .(スペック, 係数, 手組み = round(手組み, 7), fixest = round(fixest, 7),
               手組みse = round(手組みse, 7), fixestse = round(fixestse, 7),
               誤差_b = formatC(誤差_b, format = "e", digits = 1),
               誤差_se = formatC(誤差_se, format = "e", digits = 1))], row.names = FALSE)
stopifnot(all(chk1$誤差_b < 1e-8), all(chk1$誤差_se < 1e-8))
cat("→ 係数もクラスター se も一致した。**積み上げ分散の対角は fixest と同じ**である。\n")
cat(sprintf("  ssc = (N-1)/(N-k-K_FE) * G/(G-1)：%s\n",
            paste(sprintf("%s %.5f", names(SP), vapply(SP, function(x) x$ssc, 0)),
                  collapse = "、")))

# =============================================================================
# 4. theta の構成：各スペックについて「差の行」を作る
# =============================================================================
# arow[i, ] = m(h_i+Delta, .) - m(h_i, .) を係数の係数ベクトルで表したもの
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
  }
  A
}
# 年飽和の列名に "F_" が入るので作り方を合わせる（S_F__2001 など）
stopifnot(all(paste0("S_F__", keys) %in% RSET$year))

# --- Q の定義（事前固定。左辺を見ていない）-----------------------------------
hbar <- s[, .(m = mean(h)), by = gkey][order(gkey)]
top5 <- hbar[order(-m)][seq_len(NTOP), sort(gkey)]
QS <- list(Q_hist  = rep(TRUE, N),
           Q_2010  = s$gkey == "2010",
           Q_top5  = s$gkey %in% top5)
cat(sprintf("\nQ_top5 = %s（年平均 HD35 上位%d年）\n", paste(top5, collapse = ", "), NTOP))
qd <- rbindlist(lapply(names(QS), function(q) { i <- QS[[q]]
  data.table(Q = q, n = sum(i), 平均HD35 = mean(s$h[i]), 中央値 = median(s$h[i]),
             ゼロ率 = mean(s$h[i] == 0), 平均整備率 = mean(s$consol30[i])) }))
print(qd[, .(Q, n, 平均HD35 = round(平均HD35, 2), 中央値, ゼロ率 = sprintf("%.1f%%", 100*ゼロ率),
             平均整備率 = round(平均整備率, 4))], row.names = FALSE)

# =============================================================================
# 5. theta の計算と、ギャップの同時共分散
# =============================================================================
JS <- names(RSET)
theta_one <- function(q, Dl) {
  i <- QS[[q]]
  A <- lapply(JS, function(j) colMeans(arows(j, Dl)[i, , drop = FALSE]))
  names(A) <- JS
  th <- vapply(JS, function(j) sum(A[[j]] * SP[[j]]$b), 0)
  # 同時共分散：影響関数を積み上げる
  U <- vapply(JS, function(j) drop(SP[[j]]$Sg %*% drop(SP[[j]]$Rinv %*% A[[j]])), numeric(G))
  Vr <- crossprod(U)                                   # 素の sandwich（ssc 前）
  sc <- vapply(JS, function(j) sqrt(SP[[j]]$ssc), 0)
  V  <- Vr * outer(sc, sc)
  dimnames(V) <- list(JS, JS)
  list(theta = th, V = V, a = A)
}

cat("\n", strrep("=", 78), "\n5. theta_Q(Delta)：予測対数収量変化（％表示）\n",
    strrep("=", 78), "\n", sep = "")
TH <- list()
for (q in names(QS)) for (Dl in DELTAS) TH[[paste(q, Dl)]] <- theta_one(q, Dl)

TT <- rbindlist(lapply(names(QS), function(q) rbindlist(lapply(DELTAS, function(Dl) {
  r <- TH[[paste(q, Dl)]]; sd_ <- sqrt(diag(r$V))
  rbindlist(lapply(JS, function(j) data.table(
    Q = q, Delta = Dl, spec = NMS[[j]], key_ = j, theta = r$theta[[j]], se = sd_[[j]],
    t = r$theta[[j]] / sd_[[j]],
    lo = r$theta[[j]] - 1.96 * sd_[[j]], hi = r$theta[[j]] + 1.96 * sd_[[j]])))
}))))
for (q in names(QS)) {
  cat(sprintf("\n--- %s ---\n", q))
  print(TT[Q == q, .(Delta, spec, theta = pct(theta), se = pct(se, 4),
                     t = round(t, 2), `95%CI` = sprintf("[%s, %s]", pct(lo), pct(hi)))],
        row.names = FALSE)
}

# =============================================================================
# 6. 検算
# =============================================================================
cat("\n", strrep("=", 78), "\n6. 検算\n", strrep("=", 78), "\n", sep = "")

# 検算2：線形プールの theta は閉形式と一致するか
r3 <- TH[[paste("Q_hist", DMAIN)]]
cf <- coef(MOD$pool)
cl_form <- DMAIN * (cf["h"] + cf["D"] * mean(s$consol30) +
                    cf["G"] * mean(s$coast) + cf["F_"] * mean(s$forest))
cat(sprintf("検算2 線形プール theta_hist(3)：構成 %.9f、閉形式 %.9f（相対誤差 %.1e）\n",
            r3$theta[["pool"]], cl_form,
            abs(r3$theta[["pool"]] - cl_form) / abs(cl_form)))
stopifnot(abs(r3$theta[["pool"]] - cl_form) / abs(cl_form) < 1e-10)

# 検算3：pool と year は Delta について厳密に線形、bin と quad はそうでない
lin <- rbindlist(lapply(names(QS), function(q) rbindlist(lapply(JS, function(j) {
  t1 <- TT[Q == q & Delta == 1 & key_ == j, theta]
  t3 <- TT[Q == q & Delta == 3 & key_ == j, theta]
  t6 <- TT[Q == q & Delta == 6 & key_ == j, theta]
  data.table(Q = q, spec = NMS[[j]], key_ = j,
             比3対1 = t3 / t1, 比6対3 = t6 / t3,
             線形か = abs(t3 / t1 - 3) < 1e-9 && abs(t6 / t3 - 2) < 1e-9)
}))))
print(lin[, .(Q, spec, 比3対1 = round(比3対1, 4), 比6対3 = round(比6対3, 4), 線形か)],
      row.names = FALSE)
stopifnot(all(lin[key_ %in% c("pool", "year"), 線形か]))
stopifnot(!any(lin[key_ %in% c("bin", "quad"), 線形か]))
cat("検算3 → **線形プールと年飽和は Delta に厳密比例**（3.0000 / 2.0000）。\n")
cat("  **用量ビンと二次は比例しない。** ここが『Delta=3 の結果を外挿してはいけない』\n")
cat("  （outline §8.3）の数値的な中身である。\n")

# 検算4：分解が恒等式として閉じるか
gap <- rbindlist(lapply(names(QS), function(q) rbindlist(lapply(DELTAS, function(Dl) {
  r <- TH[[paste(q, Dl)]]
  rbindlist(lapply(c("bin", "quad"), function(dz) {
    cc <- function(v) { a <- numeric(length(JS)); names(a) <- JS
                        for (nm in names(v)) a[nm] <- v[nm]; a }
    g <- list(総誤差   = cc(c(pool = 1, setNames(-1, dz))),
              集約の誤り = cc(c(pool = 1, year = -1)),
              関数形の誤り = cc(c(year = 1, setNames(-1, dz))))
    rbindlist(lapply(names(g), function(nm) { a <- g[[nm]]
      v <- drop(t(a) %*% r$V %*% a); e <- sum(a * r$theta)
      data.table(Q = q, Delta = Dl, 用量 = dz, 項 = nm, 値 = e, se = sqrt(v),
                 t = e / sqrt(v), lo = e - 1.96*sqrt(v), hi = e + 1.96*sqrt(v)) }))
  }))
}))))
chk4 <- gap[, .(誤差 = 値[項 == "総誤差"] - 値[項 == "集約の誤り"] - 値[項 == "関数形の誤り"]),
            by = .(Q, Delta, 用量)]
cat(sprintf("検算4 分解の恒等式誤差：最大 %.1e（%d通りすべて）\n",
            max(abs(chk4$誤差)), nrow(chk4)))
stopifnot(max(abs(chk4$誤差)) < 1e-15)

# 検算5：独立経路。fixest 自身の coef / vcov から theta を組み直す。
# 手組み（qr + 積み上げ sandwich）とは別経路なので、点推定と SE の両方を
# 独立に裏付けられる。**T26 の教訓：分解の検算を「合計が合うか」で済ませない。**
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
cat(sprintf("検算5 独立経路（fixest の coef/vcov から組み直す。%d通り）：\n", nrow(chk5)))
cat(sprintf("  theta の相対誤差 最大 %.1e、SE の相対誤差 最大 %.1e\n",
            max(chk5$err_th), max(chk5$err_se)))
stopifnot(max(chk5$err_th) < 1e-9, max(chk5$err_se) < 1e-8)
cat("  → 積み上げ分散の**対角**が独立経路で裏付けられた。\n")

# 検算6：非対角が実質的であること（対角だけで差の区間を出すのは間違い）
cat("\n検算6 非対角の寄与（ギャップの SE は対角だけでは出ない）：\n")
nd <- rbindlist(lapply(names(QS), function(q) {
  r <- TH[[paste(q, DMAIN)]]
  f <- function(v) { a <- numeric(length(JS)); names(a) <- JS
                     for (k in names(v)) a[k] <- v[k]
                     c(se = sqrt(drop(t(a) %*% r$V %*% a)), sed = sqrt(sum(a^2 * diag(r$V)))) }
  # 大域の G（クラスター数 209）を隠さないよう CMB と命名する。theta_one は
  # numeric(G) を、ssc は G/(G-1) を使うので、ここで G を潰すと検算6 を §5 より
  # 前に動かした途端に壊れる（2026年11月28日の `/code-review` 所見10）。
  CMB <- list(集約 = c(pool = 1, year = -1), 関数形 = c(year = 1, bin = -1),
              総誤差 = c(pool = 1, bin = -1))
  rbindlist(lapply(names(CMB), function(nm) {
    z <- f(CMB[[nm]]); e <- sum(CMB[[nm]][JS] * r$theta[JS], na.rm = TRUE)
    data.table(Q = q, 項 = nm, 値 = e, se = z[["se"]], 対角のみ = z[["sed"]],
               比 = z[["sed"]] / z[["se"]], t = e / z[["se"]],
               t_対角のみ = e / z[["sed"]])
  }))
}))
print(nd[, .(Q, 項, 値 = pct(値), se = pct(se, 4), 対角のみ = pct(対角のみ, 4),
             比 = round(比, 2), t = round(t, 2), t_対角のみ = round(t_対角のみ, 2))],
      row.names = FALSE)
cat(sprintf("→ **非対角を落とすと SE が %.2f〜%.2f倍に膨らむ。** 訂正（§0.7）は実質的である。\n",
            min(nd$比), max(nd$比)))
# 対角だけなら有意でなくなる項がある＝訂正が結論に効いている
flip <- nd[abs(t) > 1.96 & abs(t_対角のみ) <= 1.96]
if (nrow(flip) > 0) {
  cat("**対角だけで区間を出すと有意でなくなる項（＝旧記述のままなら見逃していた）：**\n")
  print(flip[, .(Q, 項, 値 = pct(値), t = round(t, 2), t_対角のみ = round(t_対角のみ, 2))],
        row.names = FALSE)
} else {
  cat("（どの項も有意性の判定は変わらない。区間の幅だけが変わる）\n")
}
# 非対角が正であることは**経験的な性質**であって恒等式ではない（検算1–5 と違う）。
# 負になりうるので止めずに報告する（2026年11月28日の `/code-review` 付随所見）。
if (!all(nd$比 > 1.0))
  cat("**注意：非対角が負の項がある。** 下表の比が 1 未満の行がそれで、",
      "その項では対角のみの SE が正しい SE より小さくなる。\n")

# =============================================================================
# 7. ギャップの加法分解（本番 Delta = 3）
# =============================================================================
cat("\n", strrep("=", 78), "\n7. ギャップの加法分解（本番 Delta = 3）\n",
    strrep("=", 78), "\n", sep = "")
for (dz in c("bin", "quad")) {
  cat(sprintf("\n--- 用量スペック = %s ---\n", NMS[[dz]]))
  print(gap[Delta == DMAIN & 用量 == dz,
            .(Q, 項, 値 = pct(値), se = pct(se, 4), t = round(t, 2),
              `95%CI` = sprintf("[%s, %s]", pct(lo), pct(hi)))], row.names = FALSE)
}

cat("\n=== 本番表（outline §6.2.5.3 の枠を埋める。Delta = 3、用量 = ビン）===\n")
main_tab <- rbindlist(lapply(names(QS), function(q) {
  g <- gap[Q == q & Delta == DMAIN & 用量 == "bin"]
  th <- TT[Q == q & Delta == DMAIN]
  data.table(Q = q,
             線形プール = th[key_ == "pool", theta], 年飽和 = th[key_ == "year", theta],
             用量依存 = th[key_ == "bin", theta],
             集約の誤り = g[項 == "集約の誤り", 値], 関数形の誤り = g[項 == "関数形の誤り", 値],
             総誤差 = g[項 == "総誤差", 値], 総誤差se = g[項 == "総誤差", se],
             総誤差lo = g[項 == "総誤差", lo], 総誤差hi = g[項 == "総誤差", hi])
}))
print(main_tab[, .(Q, 線形プール = pct(線形プール), 年飽和 = pct(年飽和),
                   用量依存 = pct(用量依存), 集約の誤り = pct(集約の誤り),
                   関数形の誤り = pct(関数形の誤り),
                   総誤差 = sprintf("%s [%s, %s]", pct(総誤差), pct(総誤差lo), pct(総誤差hi)))],
      row.names = FALSE)

# =============================================================================
# 8. なぜ Q で変わるか —— +Delta でビンがどう動くか
# =============================================================================
cat("\n", strrep("=", 78), "\n8. なぜ Q で変わるか（+3日でビンがどう動くか）\n",
    strrep("=", 78), "\n", sep = "")
mv <- rbindlist(lapply(names(QS), function(q) { i <- QS[[q]]
  bf <- as.character(s$hb)[i]
  bt_ <- as.character(cut(s$h[i] + DMAIN, breaks = BRK, labels = BLAB))
  t1 <- as.data.table(table(from = bf, to = bt_))[N > 0]
  t1[, `:=`(Q = q, 比率 = N / sum(N))]
  t1[order(-N)] }))
print(mv[, .(Q, from, to, n = N, 比率 = sprintf("%.1f%%", 100 * 比率))], row.names = FALSE)

# =============================================================================
# 9. 診断A：線形プールは **Q にほとんど依らない**（構造的な事実）
# =============================================================================
cat("\n", strrep("=", 78),
    "\n9. 診断A：線形プールは Q にほとんど依らない（構造的な事実）\n",
    strrep("=", 78), "\n", sep = "")
cat("プール式は h について線形なので、m(h+D)-m(h) は **h に依らない**。\n")
cat("よって theta_pool は Q の (consol30, coast, forest) の平均にしか依存しない。\n")
cat("**「誰について問うか」を変えても答えが変わらない** —— これが RQ4 の核である。\n")
QI <- rbindlist(lapply(names(QS), function(q) { i <- QS[[q]]
  data.table(Q = q, 平均HD35 = mean(s$h[i]), E_consol30 = mean(s$consol30[i]),
             E_coast = mean(s$coast[i]), E_forest = mean(s$forest[i]),
             theta_pool = TT[Q == q & Delta == DMAIN & key_ == "pool", theta],
             theta_year = TT[Q == q & Delta == DMAIN & key_ == "year", theta],
             theta_bin  = TT[Q == q & Delta == DMAIN & key_ == "bin",  theta],
             theta_quad = TT[Q == q & Delta == DMAIN & key_ == "quad", theta]) }))
print(QI[, .(Q, 平均HD35 = round(平均HD35, 2), E_consol30 = round(E_consol30, 4),
             E_coast = round(E_coast, 3), E_forest = round(E_forest, 3),
             theta_pool = pct(theta_pool), theta_year = pct(theta_year),
             theta_bin = pct(theta_bin), theta_quad = pct(theta_quad))], row.names = FALSE)
cat(sprintf("\ntheta_pool の Q 間の幅 %.4f%%ポイント（平均 HD35 は %.2f -> %.2f 日と3倍以上違う）\n",
            100 * (max(QI$theta_pool) - min(QI$theta_pool)), min(QI$平均HD35), max(QI$平均HD35)))
cat(sprintf("対して用量ビンの幅 %.4f%%ポイント、二次の幅 %.4f%%ポイント。\n",
            100 * (max(QI$theta_bin) - min(QI$theta_bin)),
            100 * (max(QI$theta_quad) - min(QI$theta_quad))))

# =============================================================================
# 10. 診断B：用量ビンの最上位ビンは開区間で平坦である
# =============================================================================
cat("\n", strrep("=", 78),
    "\n10. 診断B：用量ビンの最上位ビンは開区間で平坦（ここが (3a) の弱点）\n",
    strrep("=", 78), "\n", sep = "")
ST <- rbindlist(lapply(names(QS), function(q) { i <- QS[[q]]
  bf <- as.character(s$hb)[i]
  bt_ <- as.character(cut(s$h[i] + DMAIN, breaks = BRK, labels = BLAB))
  st <- mean(bf == bt_); b11 <- mean(bf == "b11p" & bt_ == "b11p")
  data.table(Q = q, n = sum(i), 動かない比率 = st,
             b11p内に留まる_標本比 = b11,
             b11p内に留まる_非移動比 = b11 / st,
             最上位の平均h = if (any(bf == "b11p")) mean(s$h[i][bf == "b11p"]) else NA_real_) }))
print(ST[, .(Q, n, 動かない比率 = sprintf("%.1f%%", 100*動かない比率),
             b11p_標本比 = sprintf("%.1f%%", 100*b11p内に留まる_標本比),
             b11p_非移動比 = sprintf("%.1f%%", 100*b11p内に留まる_非移動比),
             最上位の平均h = round(最上位の平均h, 2))], row.names = FALSE)
cat("\n**b11p は h >= 11 の開区間なので、ステップ関数の中では平坦である。**\n")
cat("そこに留まる観測について (3a) は『+3日の追加的な損失ゼロ』を課す。\n")
# 注意：b11p_標本比 は **Q 全体に対する比**であって「動かない観測のうちの比」ではない。
# 後者は b11p_非移動比 の列である（2026年11月28日の `/code-review` 所見3・4）。
cat(sprintf("Q_2010 では **%.1f%% の観測がビンを動かない**。そのうち %.1f%% が b11p 内に留まり\n",
            100*ST[Q=="Q_2010", 動かない比率],
            100*ST[Q=="Q_2010", b11p内に留まる_非移動比]))
cat(sprintf("（標本比では %.1f%%、平均 %.1f 日）、残りは b6_10 内に留まる観測である。\n",
            100*ST[Q=="Q_2010", b11p内に留まる_標本比], ST[Q=="Q_2010", 最上位の平均h]))
cat("**『動かない』の制約は b11p だけでなく非移動の観測すべてに効く。**\n")
cat("→ **最も曝露の高い母集団について、ビン版は構造的に損失を記録できない。**\n")
cat("  二次版にはこの制約がない（代わりに大域的な曲率を課す）。**両者が符号で食い違う\n")
cat("  のはこのためで、どちらかが正しいのではなく、この差が関数形の不確実性である。**\n")

# =============================================================================
# 11. 診断C：異質性を許すと精度はどう変わるか（Q 依存）
# =============================================================================
cat("\n", strrep("=", 78), "\n11. 診断C：異質性を許すと精度はどう変わるか\n",
    strrep("=", 78), "\n", sep = "")
PR <- rbindlist(lapply(names(QS), function(q) {
  g <- function(j, col) TT[Q == q & Delta == DMAIN & key_ == j][[col]]
  data.table(Q = q, se_pool = g("pool","se"), se_year = g("year","se"),
             se比 = g("year","se") / g("pool","se"),
             t_pool = g("pool","t"), t_year = g("year","t")) }))
print(PR[, .(Q, se_pool = pct(se_pool, 4), se_year = pct(se_year, 4),
             se比 = round(se比, 2), t_pool = round(t_pool, 2),
             t_year = round(t_year, 2))], row.names = FALSE)
cat("\n**年別の異質性を許す代償は Q に依存する。**\n")
cat(sprintf("Q_hist では se が %.2f倍になり t が %.2f -> %.2f に落ちる（%s）が、\n",
            PR[Q=="Q_hist", se比], PR[Q=="Q_hist", t_pool], PR[Q=="Q_hist", t_year],
            if (abs(PR[Q=="Q_hist", t_year]) < 1.96) "有意性を失う" else "有意は保つ"))
cat(sprintf("Q_top5 では se 比 %.2f で **%s**（t %.2f -> %.2f）。\n",
            PR[Q=="Q_top5", se比],
            if (PR[Q=="Q_top5", se比] < 1.05) "精度はほぼ落ちない" else "精度が落ちる",
            PR[Q=="Q_top5", t_pool], PR[Q=="Q_top5", t_year]))
cat("理由は、年別スロープが**高曝露年でよく識別されている**ことである（T21・T22 の\n")
cat("重み集中と同じ事実の裏側）。**『異質性を入れると何も言えなくなる』は Q 依存の\n")
cat("主張であって、一般には成り立たない。**\n")

sv(QI, "t23_q_invariance")
sv(ST, "t23_bin_stuck")
sv(PR, "t23_precision")
sv(TT, "t23_theta")
sv(gap, "t23_gap_decomposition")
sv(main_tab, "t23_main_table")
sv(lin, "t23_delta_linearity")
sv(bt, "t23_bin_coefs")
sv(qd, "t23_q_distributions")
sv(mv, "t23_bin_moves")
sv(chk1, "t23_fixest_check")
sv(chk5, "t23_independent_check")
sv(nd, "t23_offdiag")

cat("\n完了。\n")
