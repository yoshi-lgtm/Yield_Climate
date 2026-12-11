# =============================================================================
# T36: omega の分解の軸を「年」から「県」に取る（本番スペック R3）
#
# 実行はリポジトリルート(Yield_Climate/)またはその親から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t36_pref_axis_omega.R
#
# 入力 : research/model/kanto_panel_2000_2023.csv
#        results/city_centroids.csv / city_coastdist.csv / city_forest.csv
#        research/model/output/t18_by_year.csv   （年軸の重みとの突合に使う）
#        research/model/output/t19_im_by_pref.csv（IM の県別推定値との並置に使う）
# 出力 : research/model/output/t36_*.csv と research/model/output/t36_log.txt
#
# -----------------------------------------------------------------------------
# 位置づけ：`261004_goals_and_todo.md` の残りの順序 3「県軸の omega_p を本番
# スペックで」（T18 の残り）。T12 §7 は同じ分解を T11 期スペック（地理なし・
# 年×c 飽和なし）で出しているが、本番スペック R3 では再計算されていなかった。
#
# 恒等式（T18 と同型。軸だけ year -> pref に替える）
#   プール  : y = FE + beta h + delta D + gamma G + eta F + LEV + X g + e
#   飽和(all): y = FE + sum_p 1[p](beta_p h + delta_p D + gamma_p G + eta_p F)
#                   + LEV + X g + e
#   飽和(D)  : y = FE + sum_p 1[p] delta_p D + beta h + gamma G + eta F
#                   + LEV + X g + e        （T12 §7 と同じ立て方）
#   D = h*consol30, G = h*coast, F = h*forest
#   LEV = 年×consol30（T15）＋ 年×coast ＋ 年×forest
#
#   Dtil = D を「プール式の D 以外の全回帰子（FE 込み）」へ射影した残差 とすると
#     all : delta_pool = sum_p w_D,p delta_p                     （主項）
#                      + sum_p w_h,p beta_p                      （汚染1: heat）
#                      + sum_p w_G,p gamma_p                     （汚染2: coast）
#                      + sum_p w_F,p eta_p                       （汚染3: forest）
#     D   : delta_pool = sum_p w_D,p delta_p                     （汚染項なし）
#   w_A,g = sum_{i in g} Dtil_i A_i / sum Dtil^2
#
# 重要な構造：**Dtil は飽和の軸にも飽和の仕方にも依存しない。** プール式の
# 回帰子だけで決まる。したがって
#   (1) sum_g w_D,g = (Dtil'D)/(Dtil'Dtil) = 1 はどの軸でも厳密に成立する
#   (2) 県軸の w_D,p と年軸の w_D,t は、同じ県×年セルの重みの別々の集約である
#       -> T18 の年軸の重みとの突合が、独立な検算になる（検算C）
#   (3) w_D,p は mode が all でも D でも同一。変わるのは delta_p と汚染項だけ
# =============================================================================

suppressMessages({
  library(fixest)
  library(data.table)
})

pick <- function(cands) cands[file.exists(cands)][1]
PANEL <- pick(c("research/model/kanto_panel_2000_2023.csv",
                "Yield_Climate/research/model/kanto_panel_2000_2023.csv"))
CENTR <- pick(c("results/city_centroids.csv", "Yield_Climate/results/city_centroids.csv"))
CDIST <- pick(c("results/city_coastdist.csv", "Yield_Climate/results/city_coastdist.csv"))
FRST  <- pick(c("results/city_forest.csv", "Yield_Climate/results/city_forest.csv"))
OUT_DIR <- "research/model/output"
T18_BY  <- file.path(OUT_DIR, "t18_by_year.csv")
T19_BY  <- file.path(OUT_DIR, "t19_im_by_pref.csv")
CTRL    <- c("GSR_78", "APCP_78")
HEAT    <- "obs_HD35"
CONLEY  <- 50

stopifnot(!is.na(PANEL), !is.na(CENTR), !is.na(CDIST), !is.na(FRST))
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
save <- function(dt, name) fwrite(dt, file.path(OUT_DIR, paste0(name, ".csv")), bom = TRUE)

LOG <- file.path(OUT_DIR, "t36_log.txt")
con <- file(LOG, open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)
# NOTE: on.exit() はトップレベルでは効かない（関数の文脈が無い）。
# 末尾で明示的に sink() / close() する。source() 途中で落ちた場合に
# sink が巻き戻らないのを避けるため、ここでは on.exit を使わない。

PREF_NAME <- c("8" = "茨城", "9" = "栃木", "10" = "群馬",
               "11" = "埼玉", "12" = "千葉", "14" = "神奈川")

# -----------------------------------------------------------------------------
# データ：T18 と完全に同じ作り方（標本・標準化・列の定義）
# -----------------------------------------------------------------------------
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CENTR, encoding = "UTF-8")[, .(city_id, lon, lat)], by = "city_id")
d <- merge(d, fread(CDIST, encoding = "UTF-8")[, .(city_id, coast = coast_km)], by = "city_id")
d <- merge(d, fread(FRST,  encoding = "UTF-8")[, .(city_id, forest = forest_nbr)], by = "city_id")

vars <- c("log_yield", HEAT, "consol30", "coast", "forest", CTRL,
          "city_id", "year", "lon", "lat")
s <- d[complete.cases(d[, ..vars])]
s[, pref := city_id %/% 1000L]
years <- sort(unique(s$year))
prefs <- sort(unique(s$pref))
cat(sprintf("n = %d, 市町村 = %d, 年 = %d, 県 = %d\n",
            nrow(s), uniqueN(s$city_id), length(years), length(prefs)))
stopifnot(identical(as.integer(prefs), c(8L, 9L, 10L, 11L, 12L, 14L)))

# 競合は市町村断面で標準化（consol30 は既存文書と数値を揃えるため生のまま）
cs <- unique(s[, .(city_id, coast, forest)])
for (v in c("coast", "forest")) {
  mu <- mean(cs[[v]]); sg <- sd(cs[[v]])
  set(s, j = v, value = (s[[v]] - mu) / sg)
}

s[, D  := get(HEAT) * consol30]
s[, G  := get(HEAT) * coast]
s[, F_ := get(HEAT) * forest]

mk_lev <- function(v, tag) {
  nms <- character(0)
  for (y in years[-1]) {
    nm <- sprintf("L%s_%d", tag, y)
    set(s, j = nm, value = s[[v]] * as.integer(s$year == y))
    nms <- c(nms, nm)
  }
  nms
}
Lc <- mk_lev("consol30", "c")
Lk <- mk_lev("coast",    "k")
Lf <- mk_lev("forest",   "f")

cat("\n県別の標本と曝露:\n")
print(s[, .(n = .N, cities = uniqueN(city_id),
            mean_HD35 = round(mean(get(HEAT)), 3),
            mean_c = round(mean(consol30), 4),
            # 県平均（単位は市町村断面の SD）。SD ではない
            coast_mean = round(mean(coast), 3),
            forest_mean = round(mean(forest), 3)), by = pref][
      order(pref)][, name := PREF_NAME[as.character(pref)]][],
      row.names = FALSE)

# -----------------------------------------------------------------------------
# 共通部品
# -----------------------------------------------------------------------------
# axis = "year" でも "pref" でも使える。i(axis, v) の係数名は "axis::<lv>:<v>"
pick_idx <- function(mm, axis, v, nlev) {
  parts <- strsplit(names(coef(mm)), ":", fixed = TRUE)
  ok <- vapply(parts, function(z) length(z) >= 4 && z[1] == axis && z[4] == v,
               logical(1))
  i <- which(ok)
  if (length(i) != nlev)
    stop(sprintf("i(%s, %s) の係数が %d 本しか取れない（期待 %d）。共線で落ちた可能性",
                 axis, v, length(i), nlev))
  i[order(as.integer(vapply(parts[i], function(z) z[3], character(1))))]
}

# 隣接差分での同質性 Wald（T18 と同じ。K-1 の自由度）
wald_equal <- function(b, V) {
  K <- length(b); R <- matrix(0, K - 1, K)
  for (i in 1:(K - 1)) { R[i, i] <- 1; R[i, i + 1] <- -1 }
  Rb <- R %*% b; RV <- R %*% V %*% t(R)
  sol <- tryCatch(solve(RV), error = function(e) NULL)
  if (is.null(sol)) return(c(NA_real_, NA_real_, NA_real_))
  st <- as.numeric(t(Rb) %*% sol %*% Rb)
  # 条件数も返す（T12 §2 の「SE の破綻」を見張る）
  c(st, pchisq(st, K - 1, lower.tail = FALSE), kappa(RV, exact = TRUE))
}

# -----------------------------------------------------------------------------
# 本体：軸 axis・飽和モード mode で恒等式を立てる
#   mode = "all" : slopes も axis で飽和（汚染項が出る。T18 と同じ立て方）
#   mode = "D"   : D だけ axis で飽和（汚染項なし。T12 §7 と同じ立て方）
# -----------------------------------------------------------------------------
#   sat        : 飽和させる slopes を明示する（mode を上書きする）。
#                プール式を本番 R3 に固定したまま「対立モデルの豊かさ」だけを
#                動かすはしごに使う
run <- function(label, slopes, levels, axis = "pref", mode = "all", sat = NULL) {
  lv <- if (axis == "pref") prefs else years
  nm <- if (axis == "pref") PREF_NAME[as.character(lv)] else as.character(lv)

  sat_slopes <- if (!is.null(sat)) sat else if (mode == "all") slopes else character(0)
  stopifnot(all(sat_slopes %in% slopes))
  keep_pooled <- setdiff(slopes, sat_slopes)
  # mode は飽和集合そのものから作り直す。sat を渡したときに引数の mode が
  # そのまま表に載ると、D のみ飽和の行が "all" と記録されてしまう
  mode <- if (!length(sat_slopes)) "D" else
    if (setequal(sat_slopes, slopes)) "all" else
      paste0("D+", paste(sat_slopes, collapse = "+"))
  cat(sprintf("\n======== [%s 軸 / 飽和集合 {D%s} / mode %s] %s ========\n",
              axis,
              if (length(sat_slopes)) paste0(", ", paste(sat_slopes, collapse = ", "))
              else "", mode, label))

  # --- プール式（軸にも mode にも依らない。本番 R3 はここ） ---
  rhs_pool <- c("D", slopes, levels, CTRL)
  mp <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                                 paste(rhs_pool, collapse = " + "))),
              s, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full"))
  dpool <- unname(coef(mp)["D"]); sepool <- unname(se(mp)["D"])
  cat(sprintf("プール delta = %+.8f (SE %.8f, t %+.2f)\n",
              dpool, sepool, dpool / sepool))

  # --- 飽和式 ---
  rhs_sat <- c(sprintf("i(%s, D)", axis),
               if (length(sat_slopes)) sprintf("i(%s, %s)", axis, sat_slopes),
               keep_pooled, levels, CTRL)
  ms <- feols(as.formula(sprintf("log_yield ~ %s | city_id + year",
                                 paste(rhs_sat, collapse = " + "))),
              s, cluster = ~city_id, fixef.rm = "none", ssc = ssc(K.fixef = "full"))
  id_D <- pick_idx(ms, axis, "D", length(lv))
  bh <- coef(ms)

  # --- Dtil：D を「プール式の D 以外の全回帰子」へ射影した残差 ---
  proj <- c("D", slopes, levels, CTRL)
  M <- as.data.frame(demean(s[, ..proj], s[, .(city_id, year)]))
  lmfit <- lm(as.formula(paste("D ~", paste(c(slopes, levels, CTRL),
                                            collapse = " + "), "- 1")), data = M)
  Dtil <- as.numeric(residuals(lmfit))
  ss <- sum(Dtil^2)
  stopifnot(ss > 0, !anyNA(Dtil))

  wof <- function(A) {
    dt <- data.table(g = s[[axis]], Dtil = Dtil, A = A)[
      , .(w = sum(Dtil * A) / ss), by = g][order(g)]
    stopifnot(identical(as.integer(dt$g), as.integer(lv)))
    dt$w
  }
  wD <- wof(s$D)

  main <- sum(wD * bh[id_D])
  terms <- list()
  for (v in sat_slopes) {
    idv <- pick_idx(ms, axis, v, length(lv))
    wv <- wof(s[[v]])
    terms[[v]] <- list(w = wv, b = bh[idv], val = sum(wv * bh[idv]), idx = idv)
  }
  contam <- if (length(terms)) sum(vapply(terms, function(z) z$val, numeric(1))) else 0
  tot <- main + contam
  cat(sprintf("恒等式: 主項 %+.8f", main))
  for (v in names(terms)) cat(sprintf(" + 汚染(%s) %+.8f", v, terms[[v]]$val))
  cat(sprintf(" = %+.8f （差 %.2e）\n", tot, dpool - tot))
  cat(sprintf("        sum(omega) = %.10f   omega<0 の群 = %d / %d\n",
              sum(wD), sum(wD < 0), length(lv)))
  # sum(Dtil^2) は §2.1（恒等式の残差の大きさ）の議論に使うので必ず出す
  cat(sprintf("        sum(Dtil^2) = %.4f   相対誤差 = %.2e\n",
              ss, (dpool - tot) / dpool))
  if (length(terms)) {
    for (v in names(terms))
      cat(sprintf("        汚染(%-8s) = %+.8f = プール値の %+.1f%%   sum(w) = %.2e\n",
                  v, terms[[v]]$val, 100 * terms[[v]]$val / dpool, sum(terms[[v]]$w)))
    cat(sprintf("        汚染計 %+.8f = プール値の %+.1f%%\n",
                contam, 100 * contam / dpool))
  }

  # --- 推論：クラスターと Conley ---
  out <- list(); byg <- list()
  for (vl in c("cluster_city", sprintf("conley_%dkm", CONLEY))) {
    V <- if (vl == "cluster_city") vcov(ms) else
      suppressWarnings(vcov_conley(ms, lat = ~lat, lon = ~lon, cutoff = CONLEY,
                                   ssc = ssc(K.fixef = "full")))
    Vd <- V[id_D, id_D]; se_d <- sqrt(pmax(diag(Vd), 0))
    w <- wald_equal(bh[id_D], Vd)
    v_main <- as.numeric(t(wD) %*% Vd %*% wD)
    cat(sprintf("\n-- %s --\n", vl))
    cat(sprintf("(c') 同質性 chi2(%d) = %.2f, p = %.4g  [cond(RVR') = %.2e]\n",
                length(lv) - 1, w[1], w[2], w[3]))
    cat(sprintf("     主項 %+.8f (SE %.8f, t %+.2f)\n",
                main, sqrt(max(v_main, 0)), main / sqrt(max(v_main, 1e-300))))
    se_ct <- NA_real_
    for (v in names(terms)) {
      vv <- as.numeric(t(terms[[v]]$w) %*% V[terms[[v]]$idx, terms[[v]]$idx] %*%
                         terms[[v]]$w)
      cat(sprintf("     汚染(%-8s) %+.8f (SE %.8f, t %+.2f)\n", v,
                  terms[[v]]$val, sqrt(max(vv, 0)),
                  terms[[v]]$val / sqrt(max(vv, 1e-300))))
    }
    if (length(terms)) {
      # 汚染3項の合計は別の量（T21 §3.3）。同時 VCV で区間を出す
      idx_all <- unlist(lapply(terms, function(z) z$idx))
      w_all   <- unlist(lapply(terms, function(z) z$w))
      se_ct <- sqrt(max(as.numeric(t(w_all) %*% V[idx_all, idx_all] %*% w_all), 0))
      cat(sprintf("     汚染計     %+.8f (SE %.8f, t %+.2f)\n",
                  contam, se_ct, contam / max(se_ct, 1e-300)))
    }
    out[[vl]] <- data.table(
      spec = label, axis = axis, mode = mode, vcov = vl,
      delta_pool = dpool, se_pool = sepool, sum_Dtil2 = ss,
      rel_err = (dpool - tot) / dpool,
      sum_omega = sum(wD), n_neg_omega = sum(wD < 0),
      wald = w[1], wald_p = w[2], wald_cond = w[3],
      main = main, se_main = sqrt(max(v_main, 0)),
      contam_total = contam, se_contam = se_ct,
      contam_pct = 100 * contam / dpool, identity_err = dpool - tot)
    byg[[vl]] <- data.table(
      spec = label, axis = axis, mode = mode, vcov = vl,
      g = lv, name = nm, omega = wD, delta = bh[id_D], se_delta = se_d,
      t_delta = bh[id_D] / pmax(se_d, 1e-300),
      contrib = wD * bh[id_D], share = 100 * wD * bh[id_D] / dpool)
  }
  ct <- if (length(terms))
    rbindlist(lapply(names(terms), function(v)
      data.table(spec = label, axis = axis, mode = mode, source = v,
                 value = terms[[v]]$val, pct = 100 * terms[[v]]$val / dpool,
                 sum_w = sum(terms[[v]]$w)))) else data.table()
  list(sum = rbindlist(out), byg = rbindlist(byg), contam = ct,
       Dtil = Dtil, ss = ss, dpool = dpool, wD = wD, delta = bh[id_D])
}

# -----------------------------------------------------------------------------
# 3段のはしご（T18 と同じ段）× 2つの飽和モード
# -----------------------------------------------------------------------------
LAD <- list(
  list(lab = "1. 地理なし・年×c なし（T11期）", sl = HEAT,              lv = character(0)),
  list(lab = "2. ＋年×c 飽和（T15）",            sl = HEAT,              lv = Lc),
  list(lab = "3. ＋coast＋forest（本番 R3）",     sl = c(HEAT, "G", "F_"), lv = c(Lc, Lk, Lf))
)

res <- list()
for (k in seq_along(LAD)) for (md in c("D", "all")) {
  res[[paste(k, md)]] <- run(LAD[[k]]$lab, LAD[[k]]$sl, LAD[[k]]$lv,
                             axis = "pref", mode = md)
}
R3_ALL <- res[["3 all"]]; R3_D <- res[["3 D"]]

sm <- rbindlist(lapply(res, function(z) z$sum))
byg <- rbindlist(lapply(res, function(z) z$byg))
ct <- rbindlist(lapply(res, function(z) z$contam), fill = TRUE)
save(sm, "t36_summary"); save(byg, "t36_by_pref"); save(ct, "t36_contamination")

# =============================================================================
# 検算A：spec 1 / mode D が T12 §7 の数値を再現するか
# =============================================================================
cat("\n\n==================== 検算A：T12 §7 の再現 ====================\n")
t12 <- data.table(
  pref  = c(8L, 9L, 10L, 11L, 12L, 14L),
  omega = c(0.2267, 0.1339, 0.1785, 0.4074, 0.0509, 0.0027),
  delta = c(0.001665, 0.004345, 0.000543, 0.000434, 0.003385, -0.000537))
a <- byg[spec == LAD[[1]]$lab & mode == "D" & vcov == "cluster_city",
         .(pref = g, omega_new = omega, delta_new = delta)]
a <- merge(a, t12, by = "pref")
a[, `:=`(d_omega = omega_new - omega, d_delta = delta_new - delta,
         name = PREF_NAME[as.character(pref)])]
print(a[, .(name, omega_new = round(omega_new, 6), omega_T12 = omega,
            d_omega = signif(d_omega, 2), delta_new = round(delta_new, 7),
            delta_T12 = delta, d_delta = signif(d_delta, 2))], row.names = FALSE)
cat(sprintf("T12 §7 のプール値 +0.00140374 との差: %.2e\n",
            res[["1 D"]]$dpool - 0.00140374))
cat(sprintf("omega の最大乖離 %.2e（T12 は小数4桁で報告）/ delta の最大乖離 %.2e（同6桁）\n",
            max(abs(a$d_omega)), max(abs(a$d_delta))))

# =============================================================================
# 検算B：mode D と mode all で omega_p が一致するか（Dtil は mode に依らない）
# =============================================================================
cat("\n==================== 検算B：omega は飽和モードに依らない ====================\n")
for (k in seq_along(LAD)) {
  wa <- res[[paste(k, "all")]]$wD; wd <- res[[paste(k, "D")]]$wD
  cat(sprintf("spec %d: max|w_all - w_D| = %.2e   max|Dtil 差| = %.2e\n", k,
              max(abs(wa - wd)),
              max(abs(res[[paste(k, "all")]]$Dtil - res[[paste(k, "D")]]$Dtil))))
}

# =============================================================================
# 検算C：県×年セルの重みが、県軸と年軸の両方へ集約されるか
#   T18 の年軸の重み（t18_by_year.csv, spec 3）と独立に突き合わせる
# =============================================================================
cat("\n==================== 検算C：県×年セル -> 県軸・年軸 ====================\n")
cell <- data.table(pref = s$pref, year = s$year,
                   num = R3_ALL$Dtil * s$D)[
  , .(w = sum(num) / R3_ALL$ss, n = .N), by = .(pref, year)]
save(cell, "t36_cell_weights")
wp <- cell[, .(w_cell = sum(w)), by = pref][order(pref)]
wp <- merge(wp, byg[spec == LAD[[3]]$lab & mode == "all" & vcov == "cluster_city",
                    .(pref = g, w_dir = omega)], by = "pref")
cat(sprintf("県軸: max|セル集約 - 直接計算| = %.2e\n", max(abs(wp$w_cell - wp$w_dir))))
wy <- cell[, .(w_cell = sum(w)), by = year][order(year)]
if (file.exists(T18_BY)) {
  t18 <- fread(T18_BY, encoding = "UTF-8")
  t18 <- t18[grepl("coast", spec), .(year, w_t18 = omega)][order(year)]
  wy <- merge(wy, t18, by = "year")
  cat(sprintf("年軸: max|セル集約 - T18 の omega_t| = %.2e  （%d 年で突合）\n",
              max(abs(wy$w_cell - wy$w_t18)), nrow(wy)))
  cat(sprintf("      2010年: セル集約 %.6f 対 T18 %.6f\n",
              wy[year == 2010L]$w_cell, wy[year == 2010L]$w_t18))
} else {
  cat("t18_by_year.csv がないので年軸の突合は飛ばした\n")
}
cat(sprintf("sum(セル重み) = %.10f\n", sum(cell$w)))
save(wy, "t36_year_check")

# =============================================================================
# 検算D：手組みの設計行列で delta_pool とクラスター SE を再現する
# =============================================================================
cat("\n==================== 検算D：手組みでプール値を再現 ====================\n")
proj3 <- c("D", HEAT, "G", "F_", Lc, Lk, Lf, CTRL)
Md <- as.matrix(demean(s[, c("log_yield", proj3), with = FALSE],
                       s[, .(city_id, year)]))
Xd <- Md[, proj3, drop = FALSE]; yd <- Md[, "log_yield"]
q <- qr(Xd)
stopifnot(q$rank == ncol(Xd), identical(q$pivot, seq_len(ncol(Xd))))
bb <- qr.coef(q, yd); uu <- as.numeric(yd - Xd %*% bb)
XtXi <- chol2inv(qr.R(q))
cl <- s$city_id; G <- uniqueN(cl)
meat <- matrix(0, ncol(Xd), ncol(Xd))
for (g in unique(cl)) {
  i <- which(cl == g); xg <- Xd[i, , drop = FALSE]
  sg <- crossprod(xg, uu[i]); meat <- meat + sg %*% t(sg)
}
N <- nrow(Xd); Kf <- length(unique(cl)) + length(years) - 1L
ssc_f <- (G / (G - 1)) * ((N - 1) / (N - ncol(Xd) - Kf))
Vcl <- XtXi %*% meat %*% XtXi * ssc_f
cat(sprintf("手組み delta = %+.10f  対 fixest %+.10f  （差 %.2e）\n",
            bb[1], R3_ALL$dpool, bb[1] - R3_ALL$dpool))
cat(sprintf("手組み SE    = %.10f  対 fixest %.10f  （差 %.2e）\n",
            sqrt(Vcl[1, 1]), sm[spec == LAD[[3]]$lab & mode == "all" &
                                  vcov == "cluster_city"]$se_pool[1],
            sqrt(Vcl[1, 1]) - sm[spec == LAD[[3]]$lab & mode == "all" &
                                   vcov == "cluster_city"]$se_pool[1]))
# Dtil を独立経路で作る（lm ではなく QR の射影）
Xo <- Xd[, -1, drop = FALSE]
Dtil2 <- as.numeric(Xd[, 1] - Xo %*% qr.coef(qr(Xo), Xd[, 1]))
cat(sprintf("Dtil の独立経路との最大差 = %.2e\n", max(abs(Dtil2 - R3_ALL$Dtil))))

# =============================================================================
# 本番 R3 の県軸の表
# =============================================================================
cat("\n\n==================== 本番 R3（県軸）の表 ====================\n")
for (md in c("all", "D")) {
  cat(sprintf("\n--- 飽和 %s ---\n", md))
  print(byg[spec == LAD[[3]]$lab & mode == md & vcov == "cluster_city",
            .(name, omega = round(omega, 4), delta = round(delta, 6),
              se = round(se_delta, 6), t = round(t_delta, 2),
              contrib = round(contrib, 7), share_pct = round(share, 1))],
        row.names = FALSE)
}

# =============================================================================
# 飽和集合のはしご：プール式を本番 R3 に固定したまま、
# 「対立モデルで県別に動かす傾き」を1本ずつ増やす
#   T22 §7 は「帰属は飽和の軸に相対的」を示した。ここでは軸を県に固定して
#   「帰属は対立モデルの豊かさにも相対的」を示す。
# =============================================================================
cat("\n\n==================== 飽和集合のはしご（軸は県・プール式は本番 R3 固定） ====================\n")
SAT_LAD <- list(
  list(tag = "S1 {D}",          sat = character(0)),
  list(tag = "S2 {D,h}",        sat = HEAT),
  list(tag = "S3 {D,h,G}",      sat = c(HEAT, "G")),
  list(tag = "S4 {D,h,G,F}",    sat = c(HEAT, "G", "F_"))
)
satres <- lapply(SAT_LAD, function(z)
  run(sprintf("本番 R3 / %s", z$tag), c(HEAT, "G", "F_"), c(Lc, Lk, Lf),
      axis = "pref", sat = z$sat))
satsum <- rbindlist(lapply(seq_along(SAT_LAD), function(i)
  cbind(tag = SAT_LAD[[i]]$tag, satres[[i]]$sum[vcov == "cluster_city"])))
satbyg <- rbindlist(lapply(seq_along(SAT_LAD), function(i)
  cbind(tag = SAT_LAD[[i]]$tag, satres[[i]]$byg[vcov == "cluster_city"])))
save(satsum, "t36_sat_ladder"); save(satbyg, "t36_sat_ladder_by_pref")
cat("\n飽和集合のはしご（市町村クラスター）:\n")
print(satsum[, .(tag, main = round(main, 6), se_main = round(se_main, 6),
                 t_main = round(main / se_main, 2),
                 main_pct = round(100 * main / delta_pool, 1),
                 contam = round(contam_total, 6),
                 contam_pct = round(100 * contam_total / delta_pool, 1),
                 t_contam = round(contam_total / se_contam, 2),
                 chi2 = round(wald, 2), p = signif(wald_p, 3),
                 err = signif(identity_err, 2))], row.names = FALSE)
cat("\n各段の delta_p（市町村クラスター）:\n")
print(dcast(satbyg, name ~ tag, value.var = "delta")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(x, 6) else x)],
  row.names = FALSE)

# 飽和集合を {D,G}（h を飽和させない）にすると符号は反転するか
cat("\n--- 補：飽和集合 {D,G}（h はプールのまま） ---\n")
r_DG <- run("本番 R3 / 補 {D,G}", c(HEAT, "G", "F_"), c(Lc, Lk, Lf),
            axis = "pref", sat = "G")

# 主項の符号は神奈川（8市町村）が作っているか：5県で同じ分解をやり直す
cat("\n==================== 補：神奈川を除いた5県で S4 を回す ====================\n")
s_full <- copy(s)
s <- s[pref != 14L]
prefs <- sort(unique(s$pref))
r_no14 <- run("本番 R3 / S4（神奈川を除く5県）", c(HEAT, "G", "F_"),
              c(Lc, Lk, Lf), axis = "pref", mode = "all")
print(r_no14$byg[vcov == "cluster_city",
                 .(name, omega = round(omega, 4), delta = round(delta, 6),
                   t = round(t_delta, 2), share = round(share, 1))],
      row.names = FALSE)
s <- s_full
prefs <- sort(unique(s$pref))
cat(sprintf("\n6県の主項 %+.6f (%.1f%%) 対 5県の主項 %+.6f (%.1f%%)\n",
            R3_ALL$sum$main[1], 100 * R3_ALL$sum$main[1] / R3_ALL$dpool,
            r_no14$sum$main[1], 100 * r_no14$sum$main[1] / r_no14$dpool))
save(rbind(cbind(set = "S4 6県", R3_ALL$sum[vcov == "cluster_city"]),
           cbind(set = "S4 5県（神奈川除く）",
                 r_no14$sum[vcov == "cluster_city"]),
           cbind(set = "補 {D,G}", r_DG$sum[vcov == "cluster_city"]),
           fill = TRUE), "t36_robustness")

# =============================================================================
# 識別の薄さ：県内に残る修飾変数の変動
#   県軸で4本の傾きを推定するので、県内断面の (c, coast, forest) の変動が
#   すべての識別源である
# =============================================================================
cat("\n==================== 県内に残る変動（県軸の識別源） ====================\n")
cw <- unique(s[, .(city_id, pref, consol30, coast, forest)])
dv <- cw[, .(cities = .N,
             sd_c = sd(consol30), sd_coast = sd(coast), sd_forest = sd(forest),
             cor_c_coast = cor(consol30, coast)), by = pref][order(pref)]
dv[, name := PREF_NAME[as.character(pref)]]
print(dv[, .(name, cities, sd_c = round(sd_c, 4), sd_coast = round(sd_coast, 3),
             sd_forest = round(sd_forest, 3),
             cor_c_coast = round(cor_c_coast, 3))], row.names = FALSE)
cat(sprintf("全標本の市町村断面 SD: consol30 %.4f, coast %.3f, forest %.3f\n",
            sd(cw$consol30), sd(cw$coast), sd(cw$forest)))
# 県間/県内の分散分解（市町村断面）。県ダミーへの回帰の R^2 ＝ 県間シェア
btw <- vapply(c("consol30", "coast", "forest"), function(v)
  summary(lm(as.formula(sprintf("%s ~ factor(pref)", v)), data = cw))$r.squared,
  numeric(1))
cat(sprintf("市町村断面の分散の県間シェア（県ダミーの R^2）: consol30 %.3f, coast %.3f, forest %.3f\n",
            btw["consol30"], btw["coast"], btw["forest"]))
cat("  -> coast はほぼ県間の変数、consol30 と forest はほぼ県内の変数である\n")
save(data.table(var = names(btw), between_share = as.numeric(btw)),
     "t36_between_share")
save(dv, "t36_within_pref_variation")

# 飽和式（S4）の条件数を県軸と年軸で比べる
cond_sat <- function(axis) {
  lv <- if (axis == "pref") prefs else years
  cols <- character(0)
  for (v in c("D", HEAT, "G", "F_")) for (p in lv) {
    k <- sprintf("Z_%s_%s_%s", axis, v, p)
    set(s, j = k, value = s[[v]] * as.integer(s[[axis]] == p))
    cols <- c(cols, k)
  }
  X <- as.matrix(demean(s[, c(cols, Lc, Lk, Lf, CTRL), with = FALSE],
                        s[, .(city_id, year)]))
  k <- kappa(X, exact = TRUE)
  set(s, j = cols, value = NULL)
  k
}
cat(sprintf("S4 飽和式の条件数: 県軸 %.3g / 年軸 %.3g （危険域は 1e8）\n",
            cond_sat("pref"), cond_sat("year")))

# =============================================================================
# LOPO：県を1つ落としてプール値を再推定する（本番 R3）
#   「重み最大・寄与最大・抜くと消える」が一致しないことを空間方向で確かめる
# =============================================================================
cat("\n==================== LOPO：1県除外で本番プール値はどう動くか ====================\n")
rhs3 <- paste(c("D", HEAT, "G", "F_", Lc, Lk, Lf, CTRL), collapse = " + ")
f3 <- as.formula(sprintf("log_yield ~ %s | city_id + year", rhs3))
lopo <- rbindlist(lapply(prefs, function(p) {
  sub <- s[pref != p]
  m <- feols(f3, sub, cluster = ~city_id, fixef.rm = "none",
             ssc = ssc(K.fixef = "full"))
  nc <- sum(is.na(coef(m))) + length(m$collin.var)
  data.table(pref = p, name = PREF_NAME[as.character(p)], n = nrow(sub),
             delta_loo = unname(coef(m)["D"]), se_loo = unname(se(m)["D"]),
             n_collin = nc)
}))
lopo[, `:=`(t_loo = delta_loo / se_loo,
            chg = delta_loo - R3_ALL$dpool,
            chg_pct = 100 * (delta_loo - R3_ALL$dpool) / R3_ALL$dpool)]
lopo <- merge(lopo, byg[spec == LAD[[3]]$lab & mode == "all" &
                          vcov == "cluster_city", .(pref = g, omega, share)],
              by = "pref")
print(lopo[order(pref), .(name, n, omega = round(omega, 4),
                          share_pct = round(share, 1),
                          delta_loo = round(delta_loo, 6), t_loo = round(t_loo, 2),
                          chg_pct = round(chg_pct, 1), n_collin)],
      row.names = FALSE)
save(lopo, "t36_lopo")
cat(sprintf("\n本番プール delta = %+.6f (t %+.2f)\n",
            R3_ALL$dpool, R3_ALL$dpool / sm[spec == LAD[[3]]$lab & mode == "all" &
                                              vcov == "cluster_city"]$se_pool[1]))
b3 <- byg[spec == LAD[[3]]$lab & mode == "all" & vcov == "cluster_city"]
cat(sprintf("重み最大 : %s (omega %.4f)\n", b3[which.max(abs(omega))]$name,
            b3[which.max(abs(omega))]$omega))
cat(sprintf("寄与最大 : %s (share %+.1f%%)\n", b3[which.max(abs(share))]$name,
            b3[which.max(abs(share))]$share))
cat(sprintf("抜くと最も動く : %s (%+.1f%%)\n", lopo[which.max(abs(chg_pct))]$name,
            lopo[which.max(abs(chg_pct))]$chg_pct))

# =============================================================================
# IM（T19 スペック A）との並置：同じ「県別」だが estimand が違う（T12 §7.1）
# =============================================================================
if (file.exists(T19_BY)) {
  cat("\n==================== IM の県別推定値との並置 ====================\n")
  im <- fread(T19_BY, encoding = "UTF-8")
  imA <- im[grepl("^A ", spec), .(pref, im_A = est)]
  cmp <- merge(b3[, .(pref = g, name, omega, delta_decomp = delta, share)],
               imA, by = "pref")
  cmp[, sign_agree := sign(delta_decomp) == sign(im_A)]
  print(cmp[order(pref), .(name, omega = round(omega, 4),
                           delta_decomp = round(delta_decomp, 6),
                           im_A = round(im_A, 6), sign_agree)], row.names = FALSE)
  cat(sprintf("符号が一致する県 = %d / 6   相関 = %.3f\n",
              sum(cmp$sign_agree), cor(cmp$delta_decomp, cmp$im_A)))
  # IM：G=6 の群別推定値に t 検定（群間独立・群内は任意の従属）
  im_t <- function(x) mean(x) / (sd(x) / sqrt(length(x)))
  cat(sprintf("IM（スペック A）: 平均 %+.6f, t(5) = %+.2f, p = %.3f\n",
              mean(cmp$im_A), im_t(cmp$im_A),
              2 * pt(-abs(im_t(cmp$im_A)), length(cmp$im_A) - 1)))
  cat(sprintf("分解の delta_p : 等重み平均 %+.6f, t(5) = %+.2f, p = %.3f\n",
              mean(cmp$delta_decomp), im_t(cmp$delta_decomp),
              2 * pt(-abs(im_t(cmp$delta_decomp)), nrow(cmp) - 1)))
  cat(sprintf("分解の omega 加重（＝主項）%+.6f 対 プール値 %+.6f\n",
              sum(cmp$omega * cmp$delta_decomp), R3_ALL$dpool))
  # 神奈川（8市町村・177行）は点推定として読まないと決めているので、
  # 相関と等重み平均がそれ1県に依存していないかを必ず見る
  cat("\n1県除外で相関と等重み平均がどう動くか:\n")
  loo_im <- rbindlist(lapply(seq_len(nrow(cmp)), function(i) {
    z <- cmp[-i]
    data.table(dropped = cmp$name[i], cor = cor(z$delta_decomp, z$im_A),
               mean_decomp = mean(z$delta_decomp), mean_im = mean(z$im_A),
               t_decomp = mean(z$delta_decomp) /
                 (sd(z$delta_decomp) / sqrt(nrow(z))))
  }))
  print(loo_im[, .(dropped, cor = round(cor, 3),
                   mean_decomp = signif(mean_decomp, 4),
                   t_decomp = round(t_decomp, 2),
                   mean_im = signif(mean_im, 4))], row.names = FALSE)
  cat(sprintf("全6県: 相関 %.3f, 分解の等重み平均 %+.6f\n",
              cor(cmp$delta_decomp, cmp$im_A), mean(cmp$delta_decomp)))
  k <- loo_im[dropped == "神奈川"]
  cat(sprintf("神奈川を除くと: 相関 %.3f（%.3f から）, 等重み平均 %+.6f（%+.6f から）\n",
              k$cor, cor(cmp$delta_decomp, cmp$im_A),
              k$mean_decomp, mean(cmp$delta_decomp)))
  save(cmp, "t36_vs_im"); save(loo_im, "t36_vs_im_loo")
}

# =============================================================================
# 年軸での再実行（軸を替えたこと以外は同じコードであることの確認）
# =============================================================================
cat("\n==================== 対照：同じ関数を年軸で回す ====================\n")
# mode = "all" は T18 の再現（検算E）。mode = "D" は県軸の S1 と
# 突き合わせるための**同じ飽和集合の**年軸値（§0.7 の like-for-like 比較）
ry  <- run(LAD[[3]]$lab, c(HEAT, "G", "F_"), c(Lc, Lk, Lf),
           axis = "year", mode = "all")
ryD <- run(LAD[[3]]$lab, c(HEAT, "G", "F_"), c(Lc, Lk, Lf),
           axis = "year", mode = "D")
save(rbind(ry$sum, ryD$sum, fill = TRUE), "t36_year_axis_summary")

# --- 検算E：T18 の出力ファイルと突き合わせる（定数の貼り付けではなく） ---
cat("\n==================== 検算E：T18 の出力ファイルとの突合 ====================\n")
T18_SUM <- file.path(OUT_DIR, "t18_summary.csv")
if (file.exists(T18_SUM)) {
  t18s <- fread(T18_SUM, encoding = "UTF-8")[grepl("coast", spec) &
                                               vcov == "cluster_city"]
  stopifnot(nrow(t18s) == 1L)
  cat(sprintf("主項  : 本稿 %+.11f 対 t18_summary.csv %+.11f（差 %.2e）\n",
              ry$sum$main[1], t18s$main[1], ry$sum$main[1] - t18s$main[1]))
  cat(sprintf("汚染計: 本稿 %+.11f 対 t18_summary.csv %+.11f（差 %.2e）\n",
              ry$sum$contam_total[1], t18s$contam_total[1],
              ry$sum$contam_total[1] - t18s$contam_total[1]))
  cat(sprintf("プール: 本稿 %+.11f 対 t18_summary.csv %+.11f（差 %.2e）\n",
              ry$dpool, t18s$delta_pool[1], ry$dpool - t18s$delta_pool[1]))
  t18c <- fread(file.path(OUT_DIR, "t18_contamination.csv"),
                encoding = "UTF-8")[grepl("coast", spec)]
  myct <- ry$contam[, .(source, value)]
  cmpct <- merge(myct, t18c[, .(source, t18 = value)], by = "source")
  cat("汚染の内訳:\n")
  print(cmpct[, .(source, mine = signif(value, 8), t18 = signif(t18, 8),
                  diff = signif(value - t18, 2))], row.names = FALSE)
  cat(sprintf("内訳の最大差 = %.2e\n", max(abs(cmpct$value - cmpct$t18))))
} else {
  cat("t18_summary.csv が無いので検算E は飛ばした\n")
}

# --- §0.7 の like-for-like：同じ飽和集合での年軸と県軸の同質性検定 ---
cat("\n==================== 同質性検定：軸 × 飽和集合（like-for-like） ====================\n")
hom <- rbindlist(list(
  ryD$sum[vcov == "cluster_city", .(axis, mode, df = length(years) - 1L,
                                    wald, wald_p)],
  ry$sum[vcov == "cluster_city",  .(axis, mode, df = length(years) - 1L,
                                    wald, wald_p)],
  sm[spec == LAD[[3]]$lab & mode == "D" & vcov == "cluster_city",
     .(axis, mode, df = length(prefs) - 1L, wald, wald_p)],
  sm[spec == LAD[[3]]$lab & mode == "all" & vcov == "cluster_city",
     .(axis, mode, df = length(prefs) - 1L, wald, wald_p)]))
print(hom[, .(axis, mode, df, chi2 = round(wald, 2), p = signif(wald_p, 3))],
      row.names = FALSE)
save(hom, "t36_homogeneity")
cat("** 比べてよいのは同じ mode の行どうしである（飽和集合が違えば別の帰無仮説）\n")

# 15本。増やしたときにここを忘れない（/code-review 所見11）
OUTS <- c("summary", "by_pref", "contamination", "cell_weights", "year_check",
          "lopo", "vs_im", "vs_im_loo", "sat_ladder", "sat_ladder_by_pref",
          "robustness", "within_pref_variation", "between_share",
          "homogeneity", "year_axis_summary")
cat(sprintf("\n出力 %d 本: research/model/output/t36_{%s}.csv\n",
            length(OUTS), paste(OUTS, collapse = ",")))
miss <- OUTS[!file.exists(file.path(OUT_DIR, paste0("t36_", OUTS, ".csv")))]
extra <- setdiff(sub("^t36_", "", sub("\\.csv$", "",
                 list.files(OUT_DIR, "^t36_.*\\.csv$"))), OUTS)
if (length(miss)) cat(sprintf("  !! 書かれていない: %s\n", paste(miss, collapse = ", ")))
if (length(extra)) cat(sprintf("  !! 一覧にない: %s\n", paste(extra, collapse = ", ")))
if (!length(miss) && !length(extra)) cat("  一覧と実際の出力が一致している\n")
cat("ログ: research/model/output/t36_log.txt\n")
sink()
close(con)
