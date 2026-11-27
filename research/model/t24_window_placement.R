# =============================================================================
# T24: 曝露窓の「置き場所」の内生性
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t24_window_placement.R
#   （先に python research/model/t24_build_clim_window.py を回しておく）
#
# 動機（261127_causal_moderation_policy.md §2）
#   曝露窓には2属性ある。
#     長さ     obs_n_days（都県別 43-62日）  … 決着済み（S1 §1。c40 と相関 0.998）
#     置き場所 heading_doy（年ごとに気温で動く。-3.64日/℃） … **未検証**
#   c40_HD35 は長さだけを固定し、置き場所は同じ年次アンカー出穂日のままなので
#   置き場所の内生性には触っていない（相関 0.998 がその証拠）。
#
# 第1段：置き場所の決まり方が consol30 で違うか（pi2）
#   heading_doy_it = a_i + tau_t + pi1*T_pre_it + pi2*(T_pre_it x consol30_i) + u
#   pi2 がゼロと区別できなければ、窓の置き場所は処置と交絡していない。
#
#   【解釈の限界を先に書く】heading_doy は移植日からの GDD 積算で**構築**されて
#   おり、transplant_doy と gdd_threshold は**都県レベル**（パネルで都県×年の
#   ユニーク値が1）である。したがって heading_doy に市町村固有の入力は
#   「その市町村の気温経路」だけで、**農家の作期調整という行動チャネルは
#   このデータでは検定できない**（261102_outline.md §4.5 の移植期の証拠も
#   都県レベル）。pi2 が検定しているのは「気温→窓の置き場所の機械的な写像が
#   consol30 で違うか」であって、行動ではない。それでも pi2 != 0 なら
#   heat x consol30 は窓経由で汚染されるので、検定する価値はある。
#
# 第2段：置き場所を固定した曝露 clim_HD35 で本番 R3 を回し直す
#   W_i = [市町村の24年平均出穂日, +obs_n_days) に窓を固定する。
#   delta_pool・4項分解・omega_2010・汚染 coast% を obs / c40 / clim で比べる。
#
# 出力 : research/model/output/t24_pi2.csv
#        research/model/output/t24_variant_decomp.csv
#        research/model/output/t24_variant_omega.csv
# =============================================================================

suppressMessages({ library(fixest); library(data.table) })

pk <- function(x) x[file.exists(x)][1]
PANEL <- pk(c("research/model/kanto_panel_2000_2023.csv",
              "Yield_Climate/research/model/kanto_panel_2000_2023.csv"))
CD  <- pk(c("results/city_coastdist.csv", "Yield_Climate/results/city_coastdist.csv"))
FR  <- pk(c("results/city_forest.csv",    "Yield_Climate/results/city_forest.csv"))
stopifnot(!is.na(PANEL), !is.na(CD), !is.na(FR))
OUT <- file.path(dirname(PANEL), "output")
stopifnot(dir.exists(OUT))
CLIM <- file.path(OUT, "t24_clim_heat.csv")
if (!file.exists(CLIM))
  stop("先に python research/model/t24_build_clim_window.py を実行すること: ", CLIM)

CTRL <- c("GSR_78", "APCP_78")
sv <- function(x, nm) { p <- file.path(OUT, paste0(nm, ".csv")); fwrite(x, p, bom = TRUE)
                        cat(sprintf("  -> %s\n", p)) }

# -----------------------------------------------------------------------------
# 0. 標本（T20・T21 §0 と同一の作り方。ここを変えると比較できない）
# -----------------------------------------------------------------------------
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CD, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d <- merge(d, fread(FR, encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")
cl <- fread(CLIM, encoding = "UTF-8")[, .(city_id, year, clim_HD35, T_pre, clim_win_start)]
d <- merge(d, cl, by = c("city_id", "year"), all.x = TRUE)

cs <- unique(d[, .(city_id, coast, forest)])
for (v in c("coast", "forest")) {
  mu <- mean(cs[[v]]); sg <- sd(cs[[v]]); set(d, j = v, value = (d[[v]] - mu) / sg)
}

cat(sprintf("パネル %d行 / %d市町村\n", nrow(d), uniqueN(d$city_id)))

# =============================================================================
# 第1段: 置き場所の決まり方が consol30 で違うか（pi2）
# =============================================================================
cat("\n", strrep("=", 78), "\n第1段: 窓の置き場所の気温反応は consol30 で違うか（pi2）\n",
    strrep("=", 78), "\n", sep = "")
cat("【結果変数の選び方。2026年11月27日の code-review を受けて立て直した】\n",
    "パネルの heading_doy は**アンカー済み**の系列である：\n",
    "  heading_doy = heading_gdd + offset   （09phenology_anchored.py:69）\n",
    "offset は作物統計の実測出穂期と GDD 都県平均の差で、**都県×年**の量\n",
    "（ユニーク値1、範囲 -6.99〜+6.12、都県内sd 1.75〜2.22日）。市町村内の\n",
    "出穂日の年次sd 3.62日に対して小さくない。transplant_doy と gdd_threshold\n",
    "も都県×年である。したがって city + year FE では offset が吸収されず、\n",
    "しかも T_pre と相関するので pi1・pi2 の双方が歪む。\n\n",
    "そこで**機械的な写像を直接見る**：\n",
    "  本命 (A) 結果変数を heading_gdd（アンカー前。純粋に気温経路の関数）\n",
    "  確認 (B) heading_doy のまま、FE を city + 都県^年 にして offset を吸収\n",
    "どちらも「気温→窓の置き場所の**機械的な**写像が consol30 で違うか」を見る。\n",
    "**農家の作期調整という行動チャネルはこのデータでは検定できない**\n",
    "（市町村固有の入力はその市町村の気温経路だけだから）。\n\n",
    "地理の修飾も**最初から入れる**。consol30 は forest_nbr と -0.334 で相関し、\n",
    "T_pre x forest は有意なので、落とすと pi2 に脱落変数バイアスが乗る。\n", sep = "")

hv <- c("heading_doy", "heading_gdd", "T_pre", "consol30", "coast", "forest",
        "city_id", "year", "prefecture")
h <- d[complete.cases(d[, ..hv])]
h[, `:=`(TxC = T_pre * consol30, TxG = T_pre * coast, TxF = T_pre * forest)]
cs2 <- unique(h[, .(city_id, consol30, forest)])
cat(sprintf("\n第1段の標本: %d行 / %d市町村 / %d年。cor(consol30, forest) = %+.3f\n",
            nrow(h), uniqueN(h$city_id), uniqueN(h$year),
            cor(cs2$consol30, cs2$forest)))

e1 <- function(f) feols(as.formula(f), h, cluster = ~city_id,
                        ssc = ssc(K.fixef = "full"), warn = FALSE, notes = FALSE)
specs <- list(
  "(A1) heading_gdd ~ T_pre              | city+year" =
    "heading_gdd ~ T_pre | city_id + year",
  "(A2) heading_gdd ＋整備率              | city+year" =
    "heading_gdd ~ T_pre + TxC | city_id + year",
  "(A3) heading_gdd ＋整備率＋地理【本命】| city+year" =
    "heading_gdd ~ T_pre + TxC + TxG + TxF | city_id + year",
  "(B)  heading_doy ＋整備率＋地理        | city+都県^年" =
    "heading_doy ~ T_pre + TxC + TxG + TxF | city_id + prefecture^year",
  "(C)  【撤回】heading_doy ＋整備率      | city+year" =
    "heading_doy ~ T_pre + TxC | city_id + year",
  "(D)  【撤回】heading_doy ＋整備率＋地理| city+year" =
    "heading_doy ~ T_pre + TxC + TxG + TxF | city_id + year"
)
rows <- list()
for (nm in names(specs)) {
  m <- e1(specs[[nm]]); ct <- coeftable(m)
  cat(sprintf("\n[%s]  within R2 = %.3f\n", nm, fitstat(m, "wr2")$wr2))
  print(round(ct[, 1:4, drop = FALSE], 4))
  for (v in rownames(ct))
    rows[[length(rows) + 1]] <- data.table(spec = nm, term = v, est = ct[v, 1],
                                           se = ct[v, 2], t = ct[v, 3], p = ct[v, 4])
}
pi2 <- rbindlist(rows)
sv(pi2, "t24_pi2")

# 等価性は**区間**で言う（点推定で「ゼロ」と言わない。§5.3.2 の規律）
sdc <- sd(unique(h[, .(city_id, consol30)])$consol30)
cat(sprintf("\n整備率の1標本sd = %.4f\n", sdc))
cat("\n=== pi2 を「整備率1sd あたりの日/℃」と「|pi1| に対する比」で、区間で出す ===\n")
bnd <- rbindlist(lapply(names(specs), function(nm) {
  ct <- coeftable(e1(specs[[nm]]))
  if (!"TxC" %in% rownames(ct)) return(NULL)
  p1 <- ct["T_pre", 1]; b <- ct["TxC", 1] * sdc; s <- ct["TxC", 2] * sdc
  data.table(spec = nm, pi1 = p1, pi2_sd = b, se_sd = s,
             t = ct["TxC", 3], p = ct["TxC", 4],
             lo = b - 1.96 * s, hi = b + 1.96 * s,
             絶対値上限の対pi1 = max(abs(b - 1.96 * s), abs(b + 1.96 * s)) / abs(p1))
}))
print(bnd[, .(spec, pi1 = round(pi1, 3), pi2_sd = round(pi2_sd, 4),
              t = round(t, 2), p = round(p, 3),
              CI95 = sprintf("[%+.3f, %+.3f]", lo, hi),
              上限の対pi1 = sprintf("%.1f%%", 100 * 絶対値上限の対pi1))],
      row.names = FALSE)
sv(bnd, "t24_pi2_bounds")

bA <- bnd[spec %like% "^\\(A3\\)"]; bB <- bnd[spec %like% "^\\(B\\)"]
cat(sprintf(paste0("\n【第1段の読み】本命 (A3) で pi1 = %+0.3f 日/℃、",
                   "pi2 = %+0.4f 日/℃（整備率1sd あたり、t %.2f, p %.3f）。\n",
                   "  95%%CI は [%+0.3f, %+0.3f]、絶対値の上限は |pi1| の **%.1f%%**。\n",
                   "  確認 (B) でも pi2 = %+0.4f（t %.2f）、上限は |pi1| の %.1f%%。\n",
                   "  → **点推定でゼロと言わず、「|pi1| の %.0f%% 以内」という上界で書く。**\n"),
            bA$pi1, bA$pi2_sd, bA$t, bA$p, bA$lo, bA$hi,
            100 * bA$絶対値上限の対pi1, bB$pi2_sd, bB$t,
            100 * bB$絶対値上限の対pi1,
            100 * max(bA$絶対値上限の対pi1, bB$絶対値上限の対pi1)))

# =============================================================================
# 第2段: 曝露の変種ごとに本番 R3 を回して4項分解を比べる
# =============================================================================
cat("\n", strrep("=", 78), "\n第2段: 本番 R3 を曝露の変種ごとに回す\n",
    strrep("=", 78), "\n", sep = "")

run_variant <- function(HEAT, label, common = FALSE) {
  s <- copy(d)
  # clim_HD35 は年次の出穂日に依存しないので obs より 4行多い。変種間の比較を
  # 標本差で汚さないため、common = TRUE では obs の標本に揃える。
  if (common) s <- s[!is.na(obs_HD35)]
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
  err <- dpool - (main + cH + cG + cF)

  # 主項・汚染項の SE（重みは推定誤差を持たないので同一 VCV の二次形式）
  V <- vcov(ms)
  qse <- function(id, w) { a <- numeric(nrow(V)); a[id] <- w; sqrt(drop(t(a) %*% V %*% a)) }
  i2010 <- which(keys == "2010"); stopifnot(length(i2010) == 1)

  list(
    row = data.table(
      変種 = label, n = nrow(s), 市町村 = uniqueN(s$city_id),
      平均曝露 = mean(s[[HEAT]]), ゼロ率 = mean(s[[HEAT]] == 0),
      delta_pool = dpool, SE = sepool, t = dpool / sepool,
      主項 = main, 主項t = main / qse(idD, wD), 主項比 = main / dpool,
      汚染heat = cH, 汚染heat比 = cH / dpool,
      汚染coast = cG, 汚染coast_t = cG / qse(idG, wG), 汚染coast比 = cG / dpool,
      汚染forest = cF, 汚染forest比 = cF / dpool,
      誤差 = err,
      omega_2010 = wD[i2010], 寄与_2010 = wD[i2010] * cf[idD][i2010] / dpool,
      delta_2010 = cf[idD][i2010],
      負の重み = sum(wD < 0), 水準数 = K, 重み合計 = sum(wD)),
    omega = data.table(変種 = label, year = as.integer(keys), w_D = wD,
                       delta_t = cf[idD], 寄与 = wD * cf[idD] / dpool))
}

res <- list(
  run_variant("obs_HD35",  "obs（本番。年次アンカー出穂日）"),
  run_variant("c40_HD35",  "c40（長さ40日固定・置き場所は年次）"),
  run_variant("clim_HD35", "clim（置き場所を平年に固定）"),
  run_variant("clim_HD35", "clim（obs と同一標本に揃えた版）", common = TRUE))
tab <- rbindlist(lapply(res, `[[`, "row"))
om  <- rbindlist(lapply(res, `[[`, "omega"))

num <- function(x, k = 6) formatC(x, format = "f", digits = k)
cat("\n=== 曝露の変種ごとの R3（4項分解）===\n")
print(tab[, .(変種, n, 平均曝露 = round(平均曝露, 3), ゼロ率 = sprintf("%.1f%%", 100 * ゼロ率),
              delta_pool = num(delta_pool), t = round(t, 2),
              主項比 = sprintf("%+.1f%%", 100 * 主項比),
              汚染coast比 = sprintf("%+.1f%%", 100 * 汚染coast比),
              汚染coast_t = round(汚染coast_t, 2),
              汚染heat比 = sprintf("%+.1f%%", 100 * 汚染heat比),
              汚染forest比 = sprintf("%+.1f%%", 100 * 汚染forest比),
              誤差 = formatC(誤差, format = "e", digits = 1))], row.names = FALSE)
cat("\n=== 重みの集中 ===\n")
print(tab[, .(変種, omega_2010 = round(omega_2010, 4),
              delta_2010 = num(delta_2010), 寄与_2010 = sprintf("%+.1f%%", 100 * 寄与_2010),
              負の重み = sprintf("%d/%d", 負の重み, 水準数),
              重み合計 = round(重み合計, 10))], row.names = FALSE)

b <- tab[変種 %like% "^obs"]; c3 <- tab[変種 == "clim（obs と同一標本に揃えた版）"]
cat(sprintf(paste0("\n【第2段の読み】置き場所を平年に固定すると、",
                   "delta_pool は %s -> %s（%.1f%% の変化）、\n",
                   "  汚染 coast 比は %+.1f%% -> %+.1f%%、omega_2010 は %.4f -> %.4f。\n"),
            num(b$delta_pool), num(c3$delta_pool),
            100 * (c3$delta_pool / b$delta_pool - 1),
            100 * b$汚染coast比, 100 * c3$汚染coast比, b$omega_2010, c3$omega_2010))

sv(tab, "t24_variant_decomp"); sv(om, "t24_variant_omega")
cat("\n完了。\n")
