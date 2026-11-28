# =============================================================================
# T25. 2010-2023 サブサンプル —— 「推定対象の変更」として報告する
# =============================================================================
#
# 動機（261004_goals_and_todo.md T25、261127_causal_moderation_policy.md §3）
# -------------------------------------------------------------------------
# `consol30` は2010年センサスで測られている。したがって
#
#   2000-2009年  処置を「回答者の未来」で測っている（§3.5 A3 にとって悪い）
#   2010-2023年  処置が**窓の起点**で測られる＝**先決変数**になる
#
# T5 が「時間不変は部分的にしか検証できず、検証できた範囲でも中程度」
# で終わったので、T25 は**ロバストネスではなく仮定依存を減らす主たる手当て**
# である。よって**「推定対象の変更」として報告する**。
#
# 報告の難所（これが本稿の見せ場）
# --------------------------------
# omega が新標本で**再計算される**ので、delta_pool は
#
#   (1) 標本が違う      … 各年の delta_t 自体が変わる
#   (2) 年が落ちた      … 2000-09 の寄与が消える
#   (3) 重みが違う      … 残った年の w_t が再正規化で変わる
#
# の**3つの理由で同時に動く**。単一の数値で出すと解釈不能である。
# そこで**自分の分解を自分に当てる**。主項について厳密な加法分解を作る。
#
#   M_F = Σ_{t∈F} w_t^F δ_t^F        （全標本の主項）
#   A   = Σ_{t∈S} w_t^F δ_t^F        （落ちた年の寄与を抜いただけ。Σw≠1）
#   B   = Σ_{t∈S} w_t^S δ_t^F        （重みだけ新標本のものに差し替え）
#   M_S = Σ_{t∈S} w_t^S δ_t^S        （新標本の主項）
#
#   M_S - M_F = (A - M_F)   … 落ちた年の寄与
#             + (B - A)     … 残った年の重みの変化
#             + (M_S - B)   … delta_t 自体の変化（＝標本が変わったこと）
#
# さらに delta_pool 全体は4項分解が厳密に成り立つので
#
#   delta_pool^S - delta_pool^F = (M_S - M_F) + Σ_k (汚染_k^S - 汚染_k^F)
#
# で閉じる。**どちらも恒等式なので誤差で検算できる。**
#
# 実行は**リポジトリルート**から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t25_subsample_2010.R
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

CTRL <- c("GSR_78", "APCP_78")
HEAT <- "obs_HD35"
CUT  <- 2010L                      # サブサンプルの開始年（処置の測定年）

sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }
num <- function(x, k = 6) formatC(x, format = "f", digits = k)
pct <- function(x) sprintf("%+.1f%%", 100 * x)

# -----------------------------------------------------------------------------
# 0. 標本（T20・T21・T24 §0 と同一の作り方。ここを変えると比較できない）
# -----------------------------------------------------------------------------
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CD, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d <- merge(d, fread(FR, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")

# coast・forest の標準化は**全標本の209市町村**で行う。サブサンプルで
# 再標準化すると汚染項の尺度が変わり、全標本との比較ができなくなる。
cs <- unique(d[, .(city_id, coast, forest)])
for (v in c("coast", "forest")) {
  mu <- mean(cs[[v]]); sg <- sd(cs[[v]])
  set(d, j = v, value = (d[[v]] - mu) / sg)
}
cat(sprintf("パネル %d行 / %d市町村。coast・forest は全標本 %d市町村で標準化した。\n",
            nrow(d), uniqueN(d$city_id), nrow(cs)))

# =============================================================================
# 1. 推定の本体（T21・T24 の R3 と同一仕様）
# =============================================================================
fit_r3 <- function(dat, label) {
  s <- copy(dat)
  vv <- c("log_yield", HEAT, "consol30", "coast", "forest", CTRL, "city_id", "year")
  s <- s[complete.cases(s[, ..vv])]
  s[, D := get(HEAT) * consol30]
  for (v in c("coast", "forest")) set(s, j = paste0("h_", v), value = s[[HEAT]] * s[[v]])
  s[, gkey := as.character(year)]
  keys <- sort(unique(s$gkey)); K <- length(keys)

  slopes  <- c(HEAT, "h_coast", "h_forest")
  levvars <- c("consol30", "coast", "forest")
  lv <- character(0)
  for (v in levvars) for (k in keys[-1]) {
    n <- sprintf("L%s_%s", v, k); set(s, j = n, value = s[[v]] * as.integer(s$gkey == k))
    lv <- c(lv, n)
  }
  rp <- c("D", slopes, lv, CTRL)
  rs <- c("i(gkey, D)", sprintf("i(gkey, %s)", slopes), lv, CTRL)
  ff <- function(r) as.formula(sprintf("log_yield ~ %s | city_id + year",
                                       paste(r, collapse = " + ")))
  ms <- feols(ff(rs), s, cluster = ~city_id, fixef.rm = "none",
              ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE)
  mp <- feols(ff(rp), s, cluster = ~city_id, fixef.rm = "none",
              ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE)
  dpool <- unname(coef(mp)["D"]); sepool <- unname(se(mp)["D"])

  gx <- function(m, v) {
    p <- strsplit(names(coef(m)), ":", fixed = TRUE)
    i <- which(vapply(p, function(z) length(z) >= 4 && z[1] == "gkey" && z[4] == v, logical(1)))
    i[order(vapply(p[i], function(z) z[3], character(1)))]
  }
  idD <- gx(ms, "D"); idH <- gx(ms, HEAT); idG <- gx(ms, "h_coast"); idF <- gx(ms, "h_forest")
  stopifnot(length(idD) == K, length(idH) == K, length(idG) == K, length(idF) == K)

  M  <- as.data.frame(demean(s[, ..rp], s[, .(city_id, year)]))
  Dt <- as.numeric(residuals(lm(
          as.formula(paste("D ~", paste(c(slopes, lv, CTRL), collapse = " + "), "- 1")),
          data = M)))
  ss <- sum(Dt^2); set(s, j = "Dtil", value = Dt)
  wof <- function(v) s[, .(w = sum(Dtil * get(v)) / ss), by = gkey][order(gkey)]$w
  wD <- wof("D"); wH <- wof(HEAT); wG <- wof("h_coast"); wF <- wof("h_forest")
  cf <- coef(ms)
  main <- sum(wD * cf[idD]); cH <- sum(wH * cf[idH])
  cG <- sum(wG * cf[idG]);   cF <- sum(wF * cf[idF])

  V <- vcov(ms)
  qse <- function(id, w) { a <- numeric(nrow(V)); a[id] <- w; sqrt(drop(t(a) %*% V %*% a)) }

  # delta_1 = ... = delta_K の Wald 検定（K-1 本の対比）
  R <- matrix(0, K - 1, nrow(V))
  for (j in seq_len(K - 1)) { R[j, idD[j]] <- 1; R[j, idD[K]] <- -1 }
  Rb <- R %*% cf; RV <- R %*% V %*% t(R)
  chi2 <- drop(t(Rb) %*% solve(RV) %*% Rb)

  list(
    label = label, keys = keys, K = K, n = nrow(s), G = uniqueN(s$city_id),
    dpool = dpool, sepool = sepool,
    main = main, main_se = qse(idD, wD),
    cH = cH, cG = cG, cG_se = qse(idG, wG), cF = cF,
    err = dpool - (main + cH + cG + cF),
    wD = wD, deltas = unname(cf[idD]),
    chi2 = chi2, df = K - 1, p_eq = pchisq(chi2, K - 1, lower.tail = FALSE),
    row = data.table(
      標本 = label, n = nrow(s), 市町村 = uniqueN(s$city_id), 年数 = K,
      delta_pool = dpool, SE = sepool, t = dpool / sepool,
      主項 = main, 主項t = main / qse(idD, wD), 主項比 = main / dpool,
      汚染heat = cH, 汚染heat比 = cH / dpool,
      汚染coast = cG, 汚染coast_t = cG / qse(idG, wG), 汚染coast比 = cG / dpool,
      汚染forest = cF, 汚染forest比 = cF / dpool,
      誤差 = dpool - (main + cH + cG + cF),
      負の重み = sum(wD < 0), 重み合計 = sum(wD),
      delta_t_最小 = min(cf[idD]), delta_t_最大 = max(cf[idD]),
      chi2 = chi2, df = K - 1, p_eq = pchisq(chi2, K - 1, lower.tail = FALSE)))
}

cat("\n", strrep("=", 78), "\n1. 全標本（2000-2023）と サブサンプル（", CUT, "-2023）\n",
    strrep("=", 78), "\n", sep = "")
F <- fit_r3(d,                 sprintf("全標本 2000-2023"))
S <- fit_r3(d[year >= CUT],    sprintf("サブ %d-2023", CUT))
tab <- rbindlist(list(F$row, S$row))

cat("\n=== 4項分解を並べる ===\n")
print(tab[, .(標本, n, 市町村, 年数,
              delta_pool = num(delta_pool), t = round(t, 2),
              主項 = num(主項), 主項t = round(主項t, 2), 主項比 = pct(主項比),
              汚染coast = num(汚染coast), 汚染coast_t = round(汚染coast_t, 2),
              汚染coast比 = pct(汚染coast比),
              汚染heat比 = pct(汚染heat比), 汚染forest比 = pct(汚染forest比),
              誤差 = formatC(誤差, format = "e", digits = 1))], row.names = FALSE)

cat("\n=== 重みの形と、年別傾きの等質性検定 ===\n")
print(tab[, .(標本, 負の重み = sprintf("%d/%d", 負の重み, 年数),
              重み合計 = round(重み合計, 10),
              delta_t幅 = sprintf("[%s, %s]", num(delta_t_最小), num(delta_t_最大)),
              等質性chi2 = round(chi2, 1), df,
              p = formatC(p_eq, format = "f", digits = 4))], row.names = FALSE)

# -----------------------------------------------------------------------------
# 2. 重みの残り方（事前の見込み: omega_2010 + omega_2023 ≈ 0.49 が残る）
# -----------------------------------------------------------------------------
omF <- data.table(標本 = F$label, year = as.integer(F$keys), w_D = F$wD, delta_t = F$deltas)
omS <- data.table(標本 = S$label, year = as.integer(S$keys), w_D = S$wD, delta_t = S$deltas)
om <- rbindlist(list(omF, omS))
om[, 寄与 := w_D * delta_t / ifelse(標本 == F$label, F$dpool, S$dpool)]

keep <- omF[year >= CUT, sum(w_D)]
cat(sprintf("\n全標本の重みのうち %d年以降に乗っていた分: %.4f（%.1f%%）\n",
            CUT, keep, 100 * keep))
cat(sprintf("  うち omega_2010 = %.4f、omega_2023 = %.4f（合計 %.4f）\n",
            omF[year == 2010, w_D], omF[year == 2023, w_D],
            omF[year %in% c(2010, 2023), sum(w_D)]))
cat(sprintf("サブ標本では再正規化されて omega_2010 = %.4f、omega_2023 = %.4f（合計 %.4f）\n",
            omS[year == 2010, w_D], omS[year == 2023, w_D],
            omS[year %in% c(2010, 2023), sum(w_D)]))

cat("\n=== 年別の重みと傾き（サブ標本に残る年だけ、両標本を並べる）===\n")
cmp <- merge(omF[year >= CUT, .(year, w_F = w_D, delta_F = delta_t)],
             omS[, .(year, w_S = w_D, delta_S = delta_t)], by = "year")
print(cmp[, .(year,
              w_全標本 = round(w_F, 4), w_サブ = round(w_S, 4),
              w_サブ_再正規化後の比 = round(w_S / (w_F / keep), 3),
              delta_全標本 = num(delta_F), delta_サブ = num(delta_S),
              差 = num(delta_S - delta_F))], row.names = FALSE)

# =============================================================================
# 3. 自分の分解を自分に当てる —— delta_pool が動いた理由を3つに割る
# =============================================================================
cat("\n", strrep("=", 78), "\n3. delta_pool が動いた理由の加法分解（本稿の教訓の自己適用）\n",
    strrep("=", 78), "\n", sep = "")

# 主項の3分解
M_F <- F$main
A   <- cmp[, sum(w_F * delta_F)]     # 落ちた年の寄与を抜いただけ（Σw ≠ 1）
B   <- cmp[, sum(w_S * delta_F)]     # 重みだけ新標本のものに差し替え
M_S <- S$main
stopifnot(abs(cmp[, sum(w_S * delta_S)] - M_S) < 1e-12)

t_drop <- A   - M_F   # 落ちた年の寄与
t_wgt  <- B   - A     # 残った年の重みの変化（再正規化を含む）
t_del  <- M_S - B     # delta_t 自体の変化（＝標本が変わったこと）

main3 <- data.table(
  要因 = c("(a) 2000-09年が落ちた", "(b) 残った年の重みが変わった",
           "(c) 各年の delta_t 自体が変わった", "合計（主項の変化）"),
  値 = c(t_drop, t_wgt, t_del, M_S - M_F))
main3[, `対delta_pool全標本` := 値 / F$dpool]
cat(sprintf("\n主項: %s（全標本）-> %s（サブ）\n", num(M_F), num(M_S)))
print(main3[, .(要因, 値 = num(値), 対delta_pool全標本 = pct(`対delta_pool全標本`))],
      row.names = FALSE)
cat(sprintf("  検算: (a)+(b)+(c) - (M_S - M_F) = %s\n",
            formatC(t_drop + t_wgt + t_del - (M_S - M_F), format = "e", digits = 1)))

# delta_pool 全体の分解（主項の変化 ＋ 各汚染項の変化）
full4 <- data.table(
  要因 = c("主項の変化", "汚染 heat の変化", "汚染 coast の変化", "汚染 forest の変化",
           "合計（delta_pool の変化）"),
  値 = c(M_S - M_F, S$cH - F$cH, S$cG - F$cG, S$cF - F$cF, S$dpool - F$dpool))
full4[, `対delta_pool全標本` := 値 / F$dpool]
cat(sprintf("\ndelta_pool: %s（全標本）-> %s（サブ）、変化 %.1f%%\n",
            num(F$dpool), num(S$dpool), 100 * (S$dpool / F$dpool - 1)))
print(full4[, .(要因, 値 = num(値), 対delta_pool全標本 = pct(`対delta_pool全標本`))],
      row.names = FALSE)
cat(sprintf("  検算: 4項の和 - (dpool_S - dpool_F) = %s\n",
            formatC(sum(full4$値[1:4]) - (S$dpool - F$dpool), format = "e", digits = 1)))

cat(sprintf(paste0("\n【読み】delta_pool は %s -> %s（%.1f%%）。主項の変化 %s のうち、\n",
                   "  落ちた年 %s / 重みの変化 %s / delta_t の変化 %s。\n",
                   "  **単一の数値で「サブ標本では %s だった」と書くと、この3つが混ざる。**\n"),
            num(F$dpool), num(S$dpool), 100 * (S$dpool / F$dpool - 1),
            num(M_S - M_F), num(t_drop), num(t_wgt), num(t_del), num(S$dpool)))

sv(tab, "t25_decomp"); sv(om, "t25_omega"); sv(cmp, "t25_year_compare")
sv(rbindlist(list(main3[, .(区分 = "主項の3分解", 要因, 値, 対delta_pool全標本 = `対delta_pool全標本`)],
                  full4[, .(区分 = "delta_pool の4分解", 要因, 値,
                            対delta_pool全標本 = `対delta_pool全標本`)])),
   "t25_gap_attribution")

cat("\n完了。\n")
