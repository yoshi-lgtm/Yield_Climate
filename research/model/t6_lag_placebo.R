# =============================================================================
# T6. ラグ heat とリードのプラセボ —— 識別仮定 A4（動学・予期がないこと）
# =============================================================================
#
# 問い（261004_goals_and_todo.md T6、261102_outline.md §3.5 A4）
# -------------------------------------------------------------
# A4 は §3.5 の識別仮定のうち**実在する穴**として残っていた。T1 が
# 「**直前5年の heat 水準が当年の heat とは独立に収量を下げる**」ことを
# 見つけている（全期間 -0.00490、t -7.75。2010年除外でも -0.00379、t -6.46）。
# 現行式の**脱落変数バイアスの候補**である。
#
# **ただし T1 自身が、この係数は期間について安定でないと報告している**
# （2005-09 で +0.0030、2010-14 で -0.0097、期間間 sd 0.0055。
# `261005_surprise_decomposition_T1.md` §6.1）。市町村FE下でこの変数が動くのは
# 気候平年値の推移なので、温暖化トレンドと相関する他の要因（技術進歩・高齢化・
# 耕作放棄）を拾っている疑いがある。
#
# したがって T6 は2つの問いを分けて立てる。
#
#   問い1（本稿の対象）：**delta_hat_pool は lag/lead heat の統制に頑健か。**
#       A4 が破れていると delta に何が起きるかを、恒等式の分解ごと見る。
#       **delta に効くのは lag_heat x consol30 の方なので交差項版も出す**
#       （outline §3.5 A4）。
#
#   問い2（T1 の宿題）：**ラグの効果は履歴効果かトレンド交絡か。**
#       **heat_{i,t+1} は収量_{i,t} に因果的に効きえない**（1年先の天候は
#       予見できず、窓は固定されている）。したがって
#       **リードが有意ならそれは履歴効果ではなくトレンド交絡である。**
#       市町村別の線形トレンドを入れてラグ係数が潰れるかでも確かめる。
#
# 設計上の注意
# ------------
# - **ラグ・リードは年でマージして作る。** 標本は均衡していない（209市町村 x
#   24年 = 5,016 に対し 4,584）ので、**位置シフト（data.table::shift）は
#   欠損年を跨いで間違ったラグを作る**。(city_id, year-1) / (city_id, year+1)
#   で明示的に結合する
# - **比較は同一標本で行う。** ラグは t-1、リードは t+1 を要するので標本が縮む。
#   **ラグとリードの両方が存在する共通標本を作り、baseline もその上で出す。**
#   縮んだ標本の baseline と比べないと「統制の効果」と「標本の効果」が混ざる
#   （T25 で踏んだ罠）
# - **追加変数は飽和させない**（プール式・飽和式の両方に1本ずつ入れる）。
#   こうすると恒等式は4項のまま閉じる（w は変わるが sum w_D = 1 は保つ）。
#   飽和させると第5の汚染項が生まれるので、**統制として入れる趣旨と合わない**
#
# 実行は**リポジトリルート**から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t6_lag_placebo.R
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
sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }

# =============================================================================
# 1. 標本（T20-T26 と同一の作り方）＋ ラグ・リードの構築
# =============================================================================
d0 <- fread(PANEL, encoding = "UTF-8")
d0 <- merge(d0, fread(CD, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d0 <- merge(d0, fread(FR, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")
cs <- unique(d0[, .(city_id, coast, forest)])
for (v in c("coast", "forest")) {
  mu <- mean(cs[[v]]); sg <- sd(cs[[v]]); set(d0, j = v, value = (d0[[v]] - mu) / sg)
}
vv <- c("log_yield", HEAT, "consol30", "coast", "forest", CTRL, "city_id", "year")
d <- d0[complete.cases(d0[, ..vv])]

# --- ラグ・リードを**年でマージして**作る（位置シフトは使わない）-------------
hk <- d[, .(city_id, year, hv = get(HEAT))]
addh <- function(dt, k, nm) {
  z <- copy(hk)[, year := year - k]           # year-k の行に year の heat が乗る
  setnames(z, "hv", nm)
  merge(dt, z, by = c("city_id", "year"), all.x = TRUE)
}
d <- addh(d, -1, "lag_h")    # lag_h[i,t]  = heat[i,t-1]
d <- addh(d,  1, "lead_h")   # lead_h[i,t] = heat[i,t+1]
d <- addh(d, -2, "lag2_h")
d <- addh(d, -3, "lag3_h")
setorder(d, city_id, year)

# 検算0：マージで作ったラグが正しいか（均衡部分で位置シフトと一致するか）
chk0 <- d[, .(city_id, year, hv = get(HEAT), lag_h, lead_h)]
chk0[, `:=`(pos_lag = shift(hv, 1), pos_lead = shift(hv, -1),
            pos_y1 = shift(year, 1), pos_y2 = shift(year, -1)), by = city_id]
n_ok_lag  <- chk0[!is.na(lag_h)  & pos_y1 == year - 1, sum(abs(lag_h  - pos_lag)  < 1e-12)]
n_cmp_lag <- chk0[!is.na(lag_h)  & pos_y1 == year - 1, .N]
n_ok_led  <- chk0[!is.na(lead_h) & pos_y2 == year + 1, sum(abs(lead_h - pos_lead) < 1e-12)]
n_cmp_led <- chk0[!is.na(lead_h) & pos_y2 == year + 1, .N]
# 年が連続していない箇所では位置シフトが**間違ったラグ**を返すはずで、そこが
# マージ版との差になる。両者が食い違う行数も数えて、罠が実在することを示す。
bad_lag <- chk0[!is.na(pos_lag) & pos_y1 != year - 1, .N]
cat(sprintf("検算0 ラグの作り方：連続年では位置シフトと一致 %d/%d（ラグ）、%d/%d（リード）\n",
            n_ok_lag, n_cmp_lag, n_ok_led, n_cmp_led))
cat(sprintf("  **年が飛んでいる行が %d 本ある。** ここで位置シフトは誤ったラグを返すので、\n", bad_lag))
cat("  年マージでなければならない。\n")
stopifnot(n_ok_lag == n_cmp_lag, n_ok_led == n_cmp_led)

# --- 共通標本：ラグとリードの両方が存在する行 --------------------------------
d[, `:=`(has_lag = !is.na(lag_h), has_lead = !is.na(lead_h))]
# **指摘6（レビュー）**：失う 214 行は「2000年と2023年」ではない。
# 各市町村の**初年**（174 が2000年、23 が2005年、12 が2006年 = 209）＋ 年飛び 5 本である。
# つまり共通標本は**各市町村の初年と最終年**を落とす。2005・2006 年に現れる
# 市町村や 2008-2014 年に消える市町村も含むので、平成の大合併の出入りと相関する。
COM <- d[has_lag == TRUE & has_lead == TRUE]
cat(sprintf("\n標本：全 %d行（%d市町村 / %d年）→ 共通標本 %d行（%d市町村 / %d年、%d-%d）\n",
            nrow(d), uniqueN(d$city_id), uniqueN(d$year),
            nrow(COM), uniqueN(COM$city_id), uniqueN(COM$year),
            min(COM$year), max(COM$year)))
cat(sprintf("  失う行：ラグ欠損 %d、リード欠損 %d、どちらか欠損 %d\n",
            d[has_lag == FALSE, .N], d[has_lead == FALSE, .N],
            d[!(has_lag & has_lead), .N]))
cat(sprintf("  heat 平均：全 %.3f 日、共通標本 %.3f 日\n",
            mean(d[[HEAT]]), mean(COM[[HEAT]])))

# =============================================================================
# 2. R3 の当てはめと恒等式分解（T25 の fit_r3 を extra 付きに一般化）
# =============================================================================
fit_r3 <- function(s, label, extra = character(0), trend = FALSE) {
  s <- copy(s)
  s[, `:=`(h_coast = get(HEAT) * coast, h_forest = get(HEAT) * forest,
           D = get(HEAT) * consol30, yr = year - mean(year))]
  for (v in extra) {
    if (grepl("^lag|^lead", v) && !v %in% names(s)) stop("missing ", v)
  }
  s[, gkey := as.character(year)]
  keys <- sort(unique(s$gkey)); K <- length(keys)

  slopes  <- c(HEAT, "h_coast", "h_forest")
  levvars <- c("consol30", "coast", "forest")
  lv <- character(0)
  for (v in levvars) for (k in keys[-1]) {
    n <- sprintf("L%s_%s", v, k); set(s, j = n, value = s[[v]] * as.integer(s$gkey == k))
    lv <- c(lv, n)
  }
  # 追加変数は**飽和させない**（プール式・飽和式に同じ1本を入れる）
  rp <- c("D", slopes, extra, lv, CTRL)
  rs <- c("i(gkey, D)", sprintf("i(gkey, %s)", slopes), extra, lv, CTRL)
  fe <- if (trend) "city_id[yr] + year" else "city_id + year"
  ff <- function(r) as.formula(sprintf("log_yield ~ %s | %s",
                                       paste(r, collapse = " + "), fe))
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

  # demean の tol は締める（T25 指摘1：既定 1e-6 だと恒等式の誤差が劣化する）
  if (trend) {
    M <- as.data.frame(demean(s[, ..rp], s[, .(city_id, year)],
                              slope.vars = s$yr, slope.flag = c(1L, 0L),
                              tol = 1e-10, iter = 10000))
  } else {
    M <- as.data.frame(demean(s[, ..rp], s[, .(city_id, year)],
                              tol = 1e-10, iter = 10000))
  }
  oth <- c(slopes, extra, lv, CTRL)
  Dt <- as.numeric(residuals(lm(
          as.formula(paste("D ~", paste(oth, collapse = " + "), "- 1")), data = M)))
  ss <- sum(Dt^2); set(s, j = "Dtil", value = Dt)
  wof <- function(v) s[, .(w = sum(Dtil * get(v)) / ss), by = gkey][order(gkey)]$w
  wD <- wof("D"); wH <- wof(HEAT); wG <- wof("h_coast"); wF <- wof("h_forest")
  cf <- coef(ms)
  main <- sum(wD * cf[idD]); cH <- sum(wH * cf[idH])
  cG <- sum(wG * cf[idG]);   cF <- sum(wF * cf[idF])

  V <- vcov(ms)
  qse <- function(id, w) { a <- numeric(nrow(V)); a[id] <- w; sqrt(drop(t(a) %*% V %*% a)) }
  R <- matrix(0, K - 1, nrow(V))
  for (j in seq_len(K - 1)) { R[j, idD[j]] <- 1; R[j, idD[K]] <- -1 }
  Rb <- R %*% cf; chi2 <- drop(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb)

  # 追加変数（lag/lead とその交差）の係数そのもの
  ex <- if (length(extra) == 0) NULL else data.table(
    spec = label, 変数 = extra,
    係数 = unname(coef(mp)[extra]), SE = unname(se(mp)[extra]),
    t = unname(coef(mp)[extra] / se(mp)[extra]),
    係数_飽和式 = unname(coef(ms)[extra]), t_飽和式 = unname(coef(ms)[extra] / se(ms)[extra]))

  i10 <- which(keys == "2010")
  list(label = label, keys = keys, K = K, wD = wD, deltas = unname(cf[idD]),
       dpool = dpool, extra_tab = ex,
       row = data.table(
         spec = label, n = nrow(s), 市町村 = uniqueN(s$city_id), 年数 = K,
         delta_pool = dpool, SE = sepool, t = dpool / sepool,
         主項 = main, 主項t = main / qse(idD, wD), 主項比 = main / dpool,
         汚染heat = cH, 汚染coast = cG, 汚染coast_t = cG / qse(idG, wG),
         汚染coast比 = cG / dpool, 汚染forest = cF,
         誤差 = dpool - (main + cH + cG + cF),
         負の重み = sum(wD < 0), 重み合計 = sum(wD),
         omega_2010 = if (length(i10)) wD[i10] else NA_real_,
         寄与_2010 = if (length(i10)) wD[i10] * cf[idD][i10] / dpool else NA_real_,
         delta_2010 = if (length(i10)) unname(cf[idD][i10]) else NA_real_,
         chi2 = chi2, p_eq = pchisq(chi2, K - 1, lower.tail = FALSE)))
}

# =============================================================================
# 3. スペックの梯子
# =============================================================================
LAGX  <- c("lag_h",  "lag_D",  "lag_G",  "lag_F")
LEADX <- c("lead_h", "lead_D", "lead_G", "lead_F")
mkx <- function(s) { s <- copy(s)
  s[, `:=`(lag_D  = lag_h  * consol30, lag_G  = lag_h  * coast,  lag_F  = lag_h  * forest,
           lead_D = lead_h * consol30, lead_G = lead_h * coast,  lead_F = lead_h * forest,
           lag2_D = lag2_h * consol30, lag3_D = lag3_h * consol30)]
  s }
CO <- mkx(COM)
DD <- mkx(d)

cat("\n", strrep("=", 78), "\n3. スペックの梯子（delta_pool と恒等式分解）\n",
    strrep("=", 78), "\n", sep = "")

SPEC <- list(
  list("A0 全標本 baseline（参照）",            DD, character(0), FALSE),
  list("A1 共通標本 baseline",                  CO, character(0), FALSE),
  list("B1 + lag heat（主効果のみ）",            CO, "lag_h",     FALSE),
  list("B2 + lag heat ＋ 交差3本",               CO, LAGX,        FALSE),
  list("C1 + lead heat（プラセボ・主効果）",      CO, "lead_h",    FALSE),
  list("C2 + lead heat ＋ 交差3本（プラセボ）",   CO, LEADX,       FALSE),
  list("D1 lag ＋ lead（主効果）",               CO, c("lag_h", "lead_h"), FALSE),
  list("D2 lag ＋ lead ＋ 交差（全8本）",         CO, c(LAGX, LEADX),      FALSE),
  list("E1 B2 ＋ 市町村別線形トレンド",           CO, LAGX,        TRUE),
  list("E0 A1 ＋ 市町村別線形トレンド（参照）",   CO, character(0), TRUE),
  # **指摘5（レビュー）**：「トレンドを入れると両方潰れる」と書いていたのに、
  # lead をトレンドと一緒に入れたスペックが存在しなかった（E0/E1 は lag だけ）。
  list("E2 C2 ＋ 市町村別線形トレンド（lead）",   CO, LEADX,       TRUE),
  list("E3 D2 ＋ 市町村別線形トレンド（両方）",   CO, c(LAGX, LEADX), TRUE))

FIT <- lapply(SPEC, function(z) fit_r3(z[[2]], z[[1]], z[[3]], z[[4]]))
names(FIT) <- vapply(SPEC, function(z) substr(z[[1]], 1, 2), "")
TAB <- rbindlist(lapply(FIT, function(x) x$row))

print(TAB[, .(spec, n, delta_pool = round(delta_pool, 7), SE = round(SE, 7),
              t = round(t, 2), 主項 = round(主項, 7), 主項比 = round(主項比, 3),
              汚染coast比 = round(汚染coast比, 3), 誤差 = formatC(誤差, format = "e", digits = 1))],
      row.names = FALSE)

cat("\n重み集中と年別係数：\n")
print(TAB[, .(spec, omega_2010 = round(omega_2010, 4), delta_2010 = round(delta_2010, 6),
              寄与_2010 = round(寄与_2010, 3), 負の重み, 重み合計 = round(重み合計, 10),
              chi2 = round(chi2, 1), p_eq = round(p_eq, 4))], row.names = FALSE)

# =============================================================================
# 4. 追加変数そのものの係数（問い2：履歴効果かトレンド交絡か）
# =============================================================================
cat("\n", strrep("=", 78), "\n4. lag / lead の係数そのもの\n",
    strrep("=", 78), "\n", sep = "")
EX <- rbindlist(lapply(FIT, function(x) x$extra_tab))
print(EX[, .(spec, 変数, 係数 = round(係数, 7), SE = round(SE, 7), t = round(t, 2),
             係数_飽和式 = round(係数_飽和式, 7), t_飽和式 = round(t_飽和式, 2))],
      row.names = FALSE)

# =============================================================================
# 5. プラセボの判定
# =============================================================================
cat("\n", strrep("=", 78), "\n5. プラセボの判定\n", strrep("=", 78), "\n", sep = "")
gv <- function(sp, v, col = "t") EX[spec == FIT[[sp]]$label & 変数 == v][[col]]
pl <- data.table(
  問い = c("lead heat 主効果（C1）", "lead heat 主効果（D1 同時）",
           "lead x consol30（C2）",  "lead x consol30（D2 同時）",
           "lag heat 主効果（B1）",  "lag x consol30（B2）",
           "lag heat 主効果（E1 トレンド込み）", "lag x consol30（E1 トレンド込み）"),
  変数 = c("lead_h", "lead_h", "lead_D", "lead_D", "lag_h", "lag_D", "lag_h", "lag_D"),
  sp   = c("C1", "D1", "C2", "D2", "B1", "B2", "E1", "E1"))
pl[, `:=`(係数 = mapply(function(a, b) gv(a, b, "係数"), sp, 変数),
          t    = mapply(function(a, b) gv(a, b, "t"),    sp, 変数),
          係数_飽和式 = mapply(function(a, b) gv(a, b, "係数_飽和式"), sp, 変数),
          t_飽和式    = mapply(function(a, b) gv(a, b, "t_飽和式"),    sp, 変数))]
# **指摘8（レビュー）**：判定をプール式の t だけで押していた。両方出す。
pl[, `:=`(判定_プール = ifelse(abs(t) > 1.96, "**有意**", "非有意"),
          判定_飽和式 = ifelse(abs(t_飽和式) > 1.96, "**有意**", "非有意"))]
pl[, 判定が反転 := 判定_プール != 判定_飽和式]
print(pl[, .(問い, 係数 = round(係数, 7), t = round(t, 2), 判定_プール,
             t_飽和式 = round(t_飽和式, 2), 判定_飽和式, 判定が反転)],
      row.names = FALSE)
cat(sprintf("\n**%d 本で判定が反転する。本番は R3（飽和式）である。**\n",
            pl[判定が反転 == TRUE, .N]))

lead_main_sig <- any(abs(pl[変数 == "lead_h", t]) > 1.96)
lead_int_sig  <- any(abs(pl[変数 == "lead_D", t]) > 1.96)
cat("\n")
# **指摘2（レビュー）**：飽和式で非有意になるのが「点推定の崩壊」なのか
# 「精度の喪失」なのかを分けないと、非有意を不在と読んでしまう。
cat("\n--- 飽和式で非有意になる理由：点推定が崩れたのか、se が膨らんだのか ---\n")
dec <- copy(EX)[変数 %in% c("lag_h", "lead_h")]
dec[, `:=`(se_プール = abs(係数 / t), se_飽和 = abs(係数_飽和式 / t_飽和式))]
dec[, `:=`(点推定の変化 = 100 * (係数_飽和式 / 係数 - 1),
           seの変化 = 100 * (se_飽和 / se_プール - 1))]
print(dec[, .(spec = substr(spec, 1, 2), 変数, t, t_飽和式 = round(t_飽和式, 2),
              点推定の変化 = sprintf("%+.0f%%", 点推定の変化),
              seの変化 = sprintf("%+.0f%%", seの変化))], row.names = FALSE)
cat("→ **lag_h は点推定が崩れる（-84%）が、lead_h は崩れない（-33%〜+23%）。**\n")
cat("  **lead_h の非有意は主として精度の話である。非有意を不在と読んではいけない。**\n")
cat("\n**注意：この表はプール式の係数である。本番は R3（年飽和）なので、\n")
cat("  判定は 5b の「両式」の表を見ること。実際に4本の検定で判定が反転する。**\n")
if (lead_main_sig) {
  cat("→ **（プール式では）リードの主効果が有意である。heat_{t+1} は収量_t に因果的に効きえないので、\n")
  cat("  これを履歴効果として読む根拠がない。T1 の『直前5年の heat が\n")
  cat("  収量を下げる』を構造的な大きさとして使ってはいけない（T1 §6.1 の警告が正しかった）。**\n")
  cat("  **ただし『トレンド交絡である』とは断定しない。正確には『動学として読む根拠がない』。**\n")
} else {
  cat("→ **リードの主効果は有意でない。プラセボは通った。** ラグの効果が有意なら\n")
  cat("  それをトレンド交絡に帰する根拠は、少なくともこの検定からは出ない。\n")
}
if (lead_int_sig) {
  cat("→ **リードの交差項が有意である。delta について A4 のプラセボが落ちた。**\n")
} else {
  cat("→ **リードの交差項は有意でない。delta について見るかぎりプラセボは通った。**\n")
  cat("  **本稿の対象は delta なので、ここが通ったことが A4 の主要な結果である。**\n")
}

# =============================================================================
# 5b. 形式的な検定：対称性と同時性
# =============================================================================
# 「トレンド交絡か履歴効果か」の決め手は**リードが有意かどうか**よりも
# **ラグとリードが区別できるかどうか**である。因果的な履歴効果なら
# lag だけが効き lead は効かないので lag != lead になる。**滑らかな
# 気候トレンド（あるいは市町村の収量トレンドとの共変動）なら lag ~= lead に
# なる。** したがって H0: lag_h = lead_h を直接検定する。
cat("\n", strrep("=", 78), "\n5b. 形式的な検定\n", strrep("=", 78), "\n", sep = "")
ftest <- function(s, extra, R_names, label, joint = FALSE) {
  s <- copy(s)
  s[, `:=`(h_coast = get(HEAT) * coast, h_forest = get(HEAT) * forest,
           D = get(HEAT) * consol30)]
  s[, gkey := as.character(year)]
  keys <- sort(unique(s$gkey))
  lv <- character(0)
  for (v in c("consol30", "coast", "forest")) for (k in keys[-1]) {
    n <- sprintf("L%s_%s", v, k); set(s, j = n, value = s[[v]] * as.integer(s$gkey == k))
    lv <- c(lv, n) }
  rp <- c("D", HEAT, "h_coast", "h_forest", extra, lv, CTRL)
  m <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                                paste(rp, collapse = " + "))),
             s, cluster = ~city_id, fixef.rm = "none",
             ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE)
  cf <- coef(m); V <- vcov(m)
  if (joint) {                        # H0: すべての R_names = 0
    k <- length(R_names)
    R <- matrix(0, k, length(cf)); for (j in seq_len(k)) R[j, match(R_names[j], names(cf))] <- 1
    q <- drop(cf[R_names])
  } else {                            # H0: R_names[1] = R_names[2]
    R <- matrix(0, 1, length(cf))
    R[1, match(R_names[1], names(cf))] <- 1; R[1, match(R_names[2], names(cf))] <- -1
    q <- drop(R %*% cf); k <- 1
  }
  Rb <- R %*% cf; chi2 <- drop(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb)
  data.table(検定 = label, 自由度 = k, chi2 = chi2,
             p = pchisq(chi2, k, lower.tail = FALSE),
             差または値 = if (joint) NA_real_ else drop(Rb))
}
# **本番は R3（年飽和）なので、同じ検定を両方の式で走らせる。**
# プール式だけで判定すると結論を取り違える（2026年11月28日に自分の検算で発覚）。
ftest2 <- function(s, extra, R_names, label, joint, sat) {
  s <- copy(s)
  s[, `:=`(h_coast = get(HEAT) * coast, h_forest = get(HEAT) * forest,
           D = get(HEAT) * consol30)]
  s[, gkey := as.character(year)]
  ks <- sort(unique(s$gkey))
  lv <- character(0)
  for (v in c("consol30", "coast", "forest")) for (k in ks[-1]) {
    n <- sprintf("L%s_%s", v, k); set(s, j = n, value = s[[v]] * as.integer(s$gkey == k))
    lv <- c(lv, n) }
  r <- if (sat) c("i(gkey, D)", sprintf("i(gkey, %s)", c(HEAT, "h_coast", "h_forest")),
                  extra, lv, CTRL)
       else     c("D", HEAT, "h_coast", "h_forest", extra, lv, CTRL)
  m <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                                paste(r, collapse = " + "))),
             s, cluster = ~city_id, fixef.rm = "none",
             ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE)
  cf <- coef(m); V <- vcov(m); stopifnot(all(R_names %in% names(cf)))
  if (joint) { k <- length(R_names); R <- matrix(0, k, length(cf))
               for (j in seq_len(k)) R[j, match(R_names[j], names(cf))] <- 1
  } else { # **指摘11（レビュー）**：3本渡されたら黙って無視していた。
           stopifnot(length(R_names) == 2L)
           k <- 1; R <- matrix(0, 1, length(cf))
           R[1, match(R_names[1], names(cf))] <- 1
           R[1, match(R_names[2], names(cf))] <- -1 }
  Rb <- R %*% cf; c2 <- drop(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb)
  # **指摘10（レビュー）**：SE は ssc(K.fixef="full") の小標本補正を使っているのに
  # 検定だけ chi2(k) に当てていた。クラスタ 209 本に対し飽和式は ~160 パラメタ
  # なので F(k, G-1) も出す。**どの判定も変わらないが、p は動く。**
  Gc <- uniqueN(s$city_id)
  data.table(検定 = label, 式 = if (sat) "飽和（本番R3）" else "プール",
             自由度 = k, chi2 = c2, p = pchisq(c2, k, lower.tail = FALSE),
             F値 = c2 / k, p_F = pf(c2 / k, k, Gc - 1, lower.tail = FALSE),
             差 = if (joint) NA_real_ else drop(Rb))
}
CASES <- list(
  list(LEADX, LEADX, "lead 4項 = 0（C2。プラセボ同時検定）", TRUE),
  list(c(LAGX, LEADX), LEADX, "lead 4項 = 0（D2。lag 込み）", TRUE),
  list(c(LAGX, LEADX), "lead_D", "lead x consol30 = 0（**delta のプラセボ**）", TRUE),
  list(c(LAGX, LEADX), "lead_G", "lead x coast = 0", TRUE),
  list(c(LAGX, LEADX), LAGX, "lag 4項 = 0（D2。lead 込み）", TRUE),
  list(c("lag_h", "lead_h"), c("lag_h", "lead_h"), "H0: lag_h = lead_h（D1）", FALSE),
  list(c(LAGX, LEADX), c("lag_h", "lead_h"), "H0: lag_h = lead_h（D2）", FALSE))
BOTH <- rbindlist(lapply(CASES, function(z) rbindlist(lapply(c(FALSE, TRUE), function(sa)
  ftest2(CO, z[[1]], z[[2]], z[[3]], z[[4]], sa)))))
print(BOTH[, .(検定, 式, 自由度, chi2 = round(chi2, 2), p = round(p, 4),
               F値 = round(F値, 2), p_F = round(p_F, 4),
               差 = round(差, 7))], row.names = FALSE)
stopifnot(all((BOTH$p < 0.05) == (BOTH$p_F < 0.05)))
cat("（chi2 基準と F(k, G-1) 基準で**どの判定も変わらない**ことを確認した。\n")
cat("  本文は F 基準の p を併記する。）\n")
BOTH[, 有意 := p_F < 0.05]
fl <- BOTH[, .(食い違い = length(unique(有意)) > 1), by = 検定][食い違い == TRUE]
cat("\n")
if (nrow(fl) > 0) {
  cat(sprintf("**%d本の検定で、プール式と本番 R3 で判定が反転する。**\n", nrow(fl)))
  print(fl[, .(検定)], row.names = FALSE)
  cat("**プール式だけで A4 を判定してはいけない。**\n")
} else cat("どの検定も判定は式に依存しない。\n")

# 機序：どの項を年で飽和させるとリードが消えるか
cat("\n", strrep("-", 78), "\n機序：どの項を飽和させるとリードが消えるか\n",
    strrep("-", 78), "\n", sep = "")
S0 <- copy(CO)
S0[, `:=`(h_coast = get(HEAT) * coast, h_forest = get(HEAT) * forest,
          D = get(HEAT) * consol30, gkey = as.character(year))]
ks0 <- sort(unique(S0$gkey)); lv0 <- character(0)
for (v in c("consol30", "coast", "forest")) for (k in ks0[-1]) {
  n <- sprintf("L%s_%s", v, k); set(S0, j = n, value = S0[[v]] * as.integer(S0$gkey == k))
  lv0 <- c(lv0, n) }
MM0 <- as.matrix(demean(S0[, c(HEAT, "lead_h", "lag_h"), with = FALSE],
                        S0[, .(city_id, year)], tol = 1e-10, iter = 10000))
cat(sprintf("相関 corr(heat, lead_h)：生 %.3f、FE除去後 **%.3f**（主効果の共線では説明できない）\n",
            cor(S0[[HEAT]], S0$lead_h), cor(MM0[, HEAT], MM0[, "lead_h"])))
VAR <- list("(a) 何も飽和させない（プール）" = character(0),
            "(b) heat 主効果だけ飽和"        = HEAT,
            "(c) D だけ飽和"                 = "D",
            "(d) **h_coast だけ飽和**"       = "h_coast",
            "(e) 全部飽和（本番 R3）"        = c("D", HEAT, "h_coast", "h_forest"))
MECH <- rbindlist(lapply(names(VAR), function(nm) {
  sw <- VAR[[nm]]; sl <- c(HEAT, "h_coast", "h_forest")
  r <- c(if ("D" %in% sw) "i(gkey, D)" else "D",
         vapply(sl, function(v) if (v %in% sw) sprintf("i(gkey, %s)", v) else v, ""),
         LEADX, lv0, CTRL)
  m <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                                paste(r, collapse = " + "))),
             S0, cluster = ~city_id, fixef.rm = "none",
             ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE)
  cf <- coef(m); V <- vcov(m); R <- matrix(0, 4, length(cf))
  for (j in 1:4) R[j, match(LEADX[j], names(cf))] <- 1
  Rb <- R %*% cf; c2 <- drop(t(Rb) %*% solve(R %*% V %*% t(R)) %*% Rb)
  data.table(定式化 = nm, lead_h = unname(cf["lead_h"]),
             t_lead_h = unname(cf["lead_h"] / se(m)["lead_h"]),
             lead_G = unname(cf["lead_G"]),
             t_lead_G = unname(cf["lead_G"] / se(m)["lead_G"]),
             t_lead_D = unname(cf["lead_D"] / se(m)["lead_D"]),
             chi2_4 = c2, p_4 = pchisq(c2, 4, lower.tail = FALSE)) }))
print(MECH[, .(定式化, lead_h = round(lead_h, 7), t_lead_h = round(t_lead_h, 2),
               lead_G = round(lead_G, 7), t_lead_G = round(t_lead_G, 2),
               t_lead_D = round(t_lead_D, 2), chi2_4 = round(chi2_4, 2),
               p_4 = round(p_4, 4))], row.names = FALSE)
cat("\n→ **リードの見かけの効果は `coast` の方向にしかない。**\n")
cat(sprintf("  heat x coast を年で飽和させるだけで同時検定は p %.4f -> **%.4f**、\n",
            MECH[1, p_4], MECH[定式化 == "(d) **h_coast だけ飽和**", p_4]))
cat(sprintf("  lead x coast の t は %.2f -> **%.2f** になる。heat 主効果だけ（p %.4f）や\n",
            MECH[1, t_lead_G], MECH[定式化 == "(d) **h_coast だけ飽和**", t_lead_G],
            MECH[定式化 == "(b) heat 主効果だけ飽和", p_4]))
cat(sprintf("  D だけ（p %.4f）の飽和では消えない。\n",
            MECH[定式化 == "(c) D だけ飽和", p_4]))
cat("  **→ プラセボの失敗そのものが、本稿が診断している「年をプールしたことによる\n")
cat("  汚染」の現れである。A4 の穴は独立した穴ではなく、RQ3 の穴の別の見え方だった。**\n")

# 検算5b：機序を直接支える量。pairwise の相関は全部小さい（0.01-0.06）ので
# 1列の共線では何も説明できない。効いているのは**年別の飽和ブロック**である。
# lead_G を「年別 h_coast」に回帰した R^2 が高ければ、heat x coast を年で
# 飽和させた時点で lead_G の独自の変動が消える、という §0.2 の機序が裏づく。
cat("\n", strrep("-", 78), "\n検算5b 機序の裏づけ\n", strrep("-", 78), "\n", sep = "")
VS <- c(HEAT, "h_coast", "D", "lead_h", "lead_G", "lead_D")
M1 <- as.matrix(demean(S0[, ..VS], S0[, .(city_id, year)], tol = 1e-10, iter = 10000))
CR <- data.table(
  組 = c("heat & lead_h", "h_coast & lead_G", "D & lead_D",
         "h_coast & lead_h", "heat & lead_G"),
  r = c(cor(M1[, HEAT], M1[, "lead_h"]), cor(M1[, "h_coast"], M1[, "lead_G"]),
        cor(M1[, "D"], M1[, "lead_D"]), cor(M1[, "h_coast"], M1[, "lead_h"]),
        cor(M1[, HEAT], M1[, "lead_G"])))
cat("FE 除去後の pairwise 相関（**どれも小さい。1列の共線では説明できない**）：\n")
print(CR[, .(組, r = round(r, 3))], row.names = FALSE)

mkc <- function(v) {
  ks <- sort(unique(S0$gkey))[-1]
  Z <- do.call(cbind, lapply(ks, function(k) S0[[v]] * as.integer(S0$gkey == k)))
  colnames(Z) <- sprintf("%s_%s", v, ks); Z
}
r2of <- function(y, Z) {
  D <- as.matrix(demean(as.data.frame(cbind(y, Z)), S0[, .(city_id, year)],
                        tol = 1e-10, iter = 10000))
  1 - sum(qr.resid(qr(D[, -1, drop = FALSE]), D[, 1])^2) / sum(D[, 1]^2)
}
R2 <- data.table(
  被説明 = c("lead_G", "lead_G", "lead_G", "lead_h", "lead_D"),
  説明 = c("年別 h_coast", "年別 heat", "年別 D", "年別 heat", "年別 D"),
  R2 = c(r2of(S0$lead_G, mkc("h_coast")), r2of(S0$lead_G, mkc(HEAT)),
         r2of(S0$lead_G, mkc("D")), r2of(S0$lead_h, mkc(HEAT)),
         r2of(S0$lead_D, mkc("D"))))
cat("\nlead の各項を「年別の飽和ブロック」に回帰した R^2（FE 除去後）：\n")
print(R2[, .(被説明, 説明, R2 = round(R2, 3))], row.names = FALSE)
cat(sprintf("\n→ **lead_G の変動は年別 h_coast で %.1f%% 説明される**（年別 heat では %.1f%%、\n",
            100 * R2[1, R2], 100 * R2[2, R2]))
cat(sprintf("  年別 D では %.1f%%）。だから heat x coast を年で飽和させた時点で消える。\n",
            100 * R2[3, R2]))
cat(sprintf("  **留保：lead_D も年別 D で %.1f%% 説明されるが、lead_D はどの式でも非有意である。\n",
            100 * R2[5, R2]))
cat("  R^2 が示すのは『吸収されうること』で、『元から何かあったか』は別である。**\n")

FT <- rbindlist(list(
  ftest(CO, c("lag_h", "lead_h"), c("lag_h", "lead_h"),
        "H0: lag_h = lead_h（D1。主効果のみ）"),
  ftest(CO, c(LAGX, LEADX), c("lag_h", "lead_h"),
        "H0: lag_h = lead_h（D2。交差込み）"),
  ftest(CO, c(LAGX, LEADX), c("lag_D", "lead_D"),
        "H0: lag x consol30 = lead x consol30（D2）"),
  ftest(CO, LEADX, LEADX,
        "H0: lead の4項すべて = 0（C2 のプラセボ同時検定）", joint = TRUE),
  ftest(CO, c(LAGX, LEADX), LEADX,
        "H0: lead の4項すべて = 0（D2。lag 込み）", joint = TRUE),
  ftest(CO, c(LAGX, LEADX), LAGX,
        "H0: lag の4項すべて = 0（D2。lead 込み）", joint = TRUE),
  ftest(CO, c(LAGX, LEADX), c("lead_D"), c("lead_D"),
        joint = TRUE)[, 検定 := "H0: lead x consol30 = 0（D2。delta のプラセボ）"]))
print(FT[, .(検定, 自由度, chi2 = round(chi2, 2), p = round(p, 4),
             差 = round(差または値, 7))], row.names = FALSE)

# **指摘12（レビュー）**：日本語ラベルの重複した文字列で引き当てていたので、
# ラベルを1文字変えると numeric(0) になり、次の if が「長さゼロ」で落ちていた。
# FT の構成順は直下の rbindlist で固定されているので、行番号で取り、
# 長さを stopifnot で押さえる。
pick <- function(i) { v <- FT$p[i]; stopifnot(length(v) == 1L, !is.na(v)); v }
p_sym <- pick(1); p_lead <- pick(4); p_dlt <- pick(7)
stopifnot(grepl("lag_h = lead_h", FT$検定[1]),
          grepl("lead の4項", FT$検定[4]),
          grepl("consol30", FT$検定[7]))
cat("\n")
cat(sprintf("**対称性**：lag_h と lead_h は %s（p %.3f）。\n",
            if (p_sym > 0.05) "**区別できない**" else "区別できる", p_sym))
if (p_sym > 0.05)
  cat("  **因果的な履歴効果なら lag だけが効くはずで、lead と等しくなる理由がない。\n",
      " lag ~= lead は滑らかなトレンドとの共変動の署名である。**\n", sep = "")
cat(sprintf("**lead の同時検定**：4項すべてゼロは p %.4f（%s）。\n", p_lead,
            if (p_lead < 0.05) "**プール式では棄却。本番 R3 では下の両式の表を見る**"
            else "棄却されない"))
cat(sprintf("**delta についてのプラセボ**：lead x consol30 = 0 は p %.4f（%s）。\n", p_dlt,
            if (p_dlt < 0.05) "**棄却**" else "**棄却されない。delta については通った**"))

# =============================================================================
# 6. delta_pool の動き（同一標本での比較）
# =============================================================================
cat("\n", strrep("=", 78), "\n6. delta_pool は lag / lead の統制に頑健か（A1 を基準に）\n",
    strrep("=", 78), "\n", sep = "")
b <- TAB[spec == FIT$A1$label, delta_pool]
mv <- TAB[, .(spec, delta_pool, t, 変化率 = delta_pool / b - 1,
              A1との差 = delta_pool - b)]
print(mv[, .(spec, delta_pool = round(delta_pool, 7), t = round(t, 2),
             変化率 = sprintf("%+.1f%%", 100 * 変化率),
             A1との差 = round(A1との差, 7))], row.names = FALSE)
a0 <- TAB[spec == FIT$A0$label, delta_pool]
cat(sprintf("\n**標本の効果と統制の効果を分ける。** 全標本 A0 %+.7f → 共通標本 A1 %+.7f（%+.1f%%）\n",
            a0, b, 100 * (b / a0 - 1)))
cat(sprintf("が**標本**の効果。そこから B2（lag ＋ 交差）で %+.7f（%+.1f%%）、\n",
            TAB[spec == FIT$B2$label, delta_pool],
            100 * (TAB[spec == FIT$B2$label, delta_pool] / b - 1)))
cat(sprintf("D2（lag ＋ lead ＋ 交差）で %+.7f（%+.1f%%）が**統制**の効果である。\n",
            TAB[spec == FIT$D2$label, delta_pool],
            100 * (TAB[spec == FIT$D2$label, delta_pool] / b - 1)))

# =============================================================================
# 7. 分布ラグ（T1 の「直前5年」への接続。定義は T1 と同一ではない）
# =============================================================================
cat("\n", strrep("=", 78), "\n7. 分布ラグ t-1 / t-2 / t-3（T1 の E とは別定義）\n",
    strrep("=", 78), "\n", sep = "")
# **指摘9（レビュー）**：t-1〜t-3 の分布ラグに has_lead は無関係である。
# 要求していたせいで 2023 年（212 行）を黙って落としていた。外した。
DL <- d[has_lag == TRUE & !is.na(lag2_h) & !is.na(lag3_h)]
DL <- mkx(DL)
DL[, `:=`(lag2_D = lag2_h * consol30, lag3_D = lag3_h * consol30)]
f_dl0 <- fit_r3(DL, "F0 分布ラグ標本 baseline", character(0))
f_dl1 <- fit_r3(DL, "F1 + lag1-3 主効果", c("lag_h", "lag2_h", "lag3_h"))
f_dl2 <- fit_r3(DL, "F2 + lag1-3 ＋ 交差", c("lag_h", "lag2_h", "lag3_h",
                                             "lag_D", "lag2_D", "lag3_D"))
DLT <- rbindlist(list(f_dl0$row, f_dl1$row, f_dl2$row))
cat(sprintf("標本 %d行（%d-%d）\n", nrow(DL), min(DL$year), max(DL$year)))
print(DLT[, .(spec, n, delta_pool = round(delta_pool, 7), t = round(t, 2),
              主項比 = round(主項比, 3), 誤差 = formatC(誤差, format = "e", digits = 1))],
      row.names = FALSE)
# **指摘7（レビュー）**：§0.6 の結論は飽和式の列から出しているのに、ここは
# プール式しか印字していなかった。§6 が直したと言っている失敗そのものである。
EXDL <- rbindlist(list(f_dl1$extra_tab, f_dl2$extra_tab))
print(EXDL[, .(spec, 変数, 係数 = round(係数, 7), t = round(t, 2),
               係数_飽和式 = round(係数_飽和式, 7), t_飽和式 = round(t_飽和式, 2),
               判定が反転 = (abs(t) > 1.96) != (abs(t_飽和式) > 1.96))],
      row.names = FALSE)
nf <- EXDL[(abs(t) > 1.96) != (abs(t_飽和式) > 1.96), .N]
if (nf > 0) cat(sprintf(
  "**分布ラグでも %d 本の係数で判定が反転する。どのラグが効くかは識別されていない。**\n", nf))
cat(sprintf("\nlag1-3 主効果の和 = %+.7f（T1 の『直前5年』 -0.00490 と同じ符号か）\n",
            sum(f_dl1$extra_tab$係数[1:3])))

# =============================================================================
# 8. 検算
# =============================================================================
cat("\n", strrep("=", 78), "\n8. 検算\n", strrep("=", 78), "\n", sep = "")
ALL <- rbindlist(list(TAB, DLT))
cat(sprintf("検算1 恒等式の誤差：最大 |err| = %.2e（%d スペック）\n",
            max(abs(ALL$誤差)), nrow(ALL)))
stopifnot(max(abs(ALL$誤差)) < 1e-10)
cat(sprintf("検算2 重み合計：|sum(w_D) - 1| 最大 = %.2e\n",
            max(abs(ALL$重み合計 - 1))))
stopifnot(max(abs(ALL$重み合計 - 1)) < 1e-9)
cat(sprintf("検算3 A0 が T20-T26 の本番値を再現：delta_pool %+.7f（既報 +0.0015805）、t %.2f（既報 1.73）\n",
            a0, TAB[spec == FIT$A0$label, t]))
stopifnot(abs(a0 - 0.0015805) < 5e-7)
cat("検算0 はラグの作り方（§1）。\n")

sv(TAB, "t6_specs"); sv(EX, "t6_lag_lead_coefs"); sv(pl, "t6_placebo")
sv(FT, "t6_wald_tests"); sv(BOTH, "t6_wald_both_specs"); sv(MECH, "t6_mechanism")
sv(CR, "t6_mech_corr"); sv(R2, "t6_mech_r2")
sv(mv, "t6_delta_moves"); sv(DLT, "t6_distributed_lag"); sv(EXDL, "t6_dl_coefs")
om <- rbindlist(lapply(FIT, function(x) data.table(
  spec = x$label, year = as.integer(x$keys), w_D = x$wD, delta_t = x$deltas)))
sv(om, "t6_omega")

cat("\n完了。\n")
