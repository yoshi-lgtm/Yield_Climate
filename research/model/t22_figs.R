# =============================================================================
# T22: 進捗報告④（research/slides/research_plan4.md）に貼られている図の再現コード
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t22_figs.R
#
# 先に research/model/t22_heat_shape.R を実行しておくこと
# （図5・図6が t22_decomp_summary.csv / t22_decomp_by_level.csv を読む）
#
# 入力 : research/model/kanto_panel_2000_2023.csv
#        results/city_centroids.csv / city_coastdist.csv / city_forest.csv
#        research/model/output/t22_decomp_summary.csv  (t22_heat_shape.R)
#        research/model/output/t22_decomp_by_level.csv (t22_heat_shape.R)
# 出力 : research/slides/figs/ に以下の7枚（research_plan4.md の貼り先）
#        fig_t22_year_weights.png   ... 図1  (md: 年別の重み)
#        fig_t22_year_contrib.png   ... 図1b (md: 年別の寄与)
#        fig_t22_dose.png           ... 図2  (md: 用量ビン3段)
#        fig_t22_delta_h.png        ... 図3  (md: delta(h) プロファイル)
#        fig_t22_hd35_hist.png      ... 図4  (md: HD35 の分布)
#        fig_t22_axis_compare.png   ... 図5  (md: 飽和軸ごとの帰属)
#        fig_t22_cell_heatmap.png   ... 図6  (md: 年×用量セルの寄与)
#
# 配色は dataviz の既定パレット（validator 通過済み）
#   diverging  : blue #2a78d6 <-> red #e34948（符号の極性）
#   sequential : blue #2a78d6（量）
#   ink        : 本文 #0b0b0b / 副 #52514e / 軸ラベル #898781
#   grid       : #e1e0d9 / baseline #c3c2b7 / surface #ffffff（スライド背景に合わせる）
# =============================================================================

suppressMessages({ library(fixest); library(data.table); library(ggplot2) })

# リポジトリルート（Yield_Climate/）から実行する想定
ROOT  <- if (dir.exists("research/model")) "." else "Yield_Climate"
OUT   <- file.path(ROOT, "research/slides/figs")
PANEL <- file.path(ROOT, "research/model/kanto_panel_2000_2023.csv")
CENTR <- file.path(ROOT, "results/city_centroids.csv")
CDIST <- file.path(ROOT, "results/city_coastdist.csv")
FRST  <- file.path(ROOT, "results/city_forest.csv")
DEC_S <- file.path(ROOT, "research/model/output/t22_decomp_summary.csv")
DEC_L <- file.path(ROOT, "research/model/output/t22_decomp_by_level.csv")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
BLUE <- "#2a78d6"; RED <- "#e34948"
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRID <- "#e1e0d9"; BASE <- "#c3c2b7"; SURF <- "#ffffff"
FONT <- "Yu Gothic"

thm <- theme_minimal(base_family = FONT, base_size = 15) +
  theme(
    plot.background  = element_rect(fill = SURF, colour = NA),
    panel.background = element_rect(fill = SURF, colour = NA),
    panel.grid.major.y = element_line(colour = GRID, linewidth = 0.35),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line.x  = element_line(colour = BASE, linewidth = 0.5),
    axis.ticks   = element_blank(),
    axis.text    = element_text(colour = INK2),
    axis.title   = element_text(colour = MUTED, size = 13),
    plot.title    = element_text(colour = INK,  size = 17, face = "bold", hjust = 0),
    plot.subtitle = element_text(colour = INK2, size = 13, hjust = 0),
    strip.text    = element_text(colour = INK,  size = 14, face = "bold", hjust = 0),
    plot.margin   = margin(10, 16, 6, 10)
  )

# -----------------------------------------------------------------------------
# データと本番スペック
# -----------------------------------------------------------------------------
d <- fread(PANEL, encoding = "UTF-8")
d <- merge(d, fread(CENTR, encoding="UTF-8")[, .(city_id, lon, lat)], by="city_id")
d <- merge(d, fread(CDIST, encoding="UTF-8")[, .(city_id, coast=coast_km)], by="city_id")
d <- merge(d, fread(FRST, encoding="UTF-8")[, .(city_id, forest=forest_nbr)], by="city_id")
CTRL <- c("GSR_78", "APCP_78")
vars <- c("log_yield","obs_HD35","consol30","coast","forest",CTRL,"city_id","year","lon","lat")
s <- d[complete.cases(d[, ..vars])]
cs <- unique(s[, .(city_id, coast, forest)])
for (v in c("coast","forest")) { mu<-mean(cs[[v]]); sg<-sd(cs[[v]]); set(s,j=v,value=(s[[v]]-mu)/sg) }
s[, h := obs_HD35]
s[, `:=`(D = h*consol30, G = h*coast, F_ = h*forest, h2 = h^2)]
s[, D2 := h2*consol30]; s[, G2 := h2*coast]; s[, F2 := h2*forest]
LAB <- c("0日","1–2日","3–5日","6–10日","11日+")
s[, hb := cut(h, breaks = c(-1,0,2,5,10,Inf), labels = LAB)]
years <- sort(unique(s$year))
LEV <- character(0)
for (tg in c("c","k","f")) {
  v <- c(c="consol30", k="coast", f="forest")[[tg]]
  for (y in years[-1]) { nm <- sprintf("L%s_%d", tg, y)
    set(s, j = nm, value = s[[v]]*as.integer(s$year==y)); LEV <- c(LEV, nm) }
}

idx_of <- function(mm, fac, v) {
  parts <- strsplit(names(coef(mm)), ":", fixed = TRUE)
  ok <- vapply(parts, function(z) length(z)>=4 && z[1]==fac && z[4]==v, logical(1))
  i <- which(ok); list(idx=i, lev=vapply(parts[i], function(z) z[3], character(1)))
}
# Dtil（プール式の D 以外の全回帰子 W への射影残差）
proj <- c("D","h","G","F_",LEV,CTRL)
M <- as.data.frame(demean(s[, ..proj], s[, .(city_id, year)]))
Dtil <- as.numeric(residuals(lm(as.formula(paste("D ~", paste(c("h","G","F_",LEV,CTRL), collapse=" + "), "- 1")), data=M)))
ss <- sum(Dtil^2)

fit_sat <- function(by) {
  f <- as.formula(sprintf("log_yield ~ %s | city_id + year",
    paste(c(sprintf("i(%s, D)", by), sprintf("i(%s, %s)", by, c("h","G","F_")), LEV, CTRL), collapse=" + ")))
  feols(f, s, cluster=~city_id, fixef.rm="none", ssc=ssc(K.fixef="full"))
}
grab <- function(by) {
  m <- fit_sat(by); i <- idx_of(m, by, "D")
  w <- data.table(g=as.character(s[[by]]), Dtil=Dtil, D=s$D)[, .(w=sum(Dtil*D)/ss), by=g]
  dt <- data.table(lev=i$lev, coef=coef(m)[i$idx], se=se(m)[i$idx])
  merge(dt, w, by.x="lev", by.y="g", all.x=TRUE)
}

# =============================================================================
# 図1：年別の重み（符号付き）
# =============================================================================
yr <- grab("year")
yr[, year := as.integer(lev)]
dpool <- 0.001580
yr[, share := 100*w*coef/dpool]
yr[, sign := ifelse(w >= 0, "正", "負")]
# 注記は「寄与の符号」で上下に振り分ける（寄与が負なら基線の下に置く）
lab <- yr[year %in% c(2010, 2015, 2023)]
lab[, `:=`(ypos = ifelse(share >= 0, w, 0),
           vj   = ifelse(share >= 0, -0.7, 1.9))]

p1 <- ggplot(yr, aes(year, w, fill = sign)) +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.5) +
  geom_col(width = 0.66) +
  geom_text(data = lab, aes(x = year, y = ypos, vjust = vj,
                            label = sprintf("寄与 %+.1f%%", share)),
            colour = INK, size = 4.4, family = FONT, fontface = "bold",
            inherit.aes = FALSE) +
  scale_fill_manual(values = c("正" = BLUE, "負" = RED), guide = "none") +
  scale_x_continuous(breaks = seq(2000, 2023, 3)) +
  scale_y_continuous(expand = expansion(mult = c(0.30, 0.18))) +
  labs(title = "重みは2010年に集中する",
       subtitle = "年別の重み w（合計 1、24年中8年は負）。注記はプール係数 +0.00158 に対する寄与",
       x = NULL, y = "重み w") + thm
ggsave(file.path(OUT, "fig_t22_year_weights.png"), p1,
       width = 11, height = 4.1, dpi = 200, bg = SURF)

# --- 図1b：年別の寄与 w_t * delta_t（単位がプール係数と同じ。棒が足し上がる） ---
yr[, contrib := w * coef]
yr[, csign := ifelse(contrib >= 0, "正", "負")]
lab2 <- yr[year %in% c(2010, 2015, 2023)]
lab2[, `:=`(vj = ifelse(contrib >= 0, -0.7, 1.7),
            hj = 0.5,
            txt = sprintf("%+.1f%%", share))]
lab2[year == 2023, `:=`(hj = 1, vj = -0.6,
                        txt = "+10.8%
（重み 0.213。2010年の 0.273 とほぼ同じ）")]

p1b <- ggplot(yr, aes(year, contrib, fill = csign)) +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.5) +
  geom_col(width = 0.66) +
  geom_text(data = lab2, aes(x = year, y = contrib, vjust = vj, hjust = hj, label = txt),
            colour = INK, size = 4.3, family = FONT, fontface = "bold",
            lineheight = 0.95, inherit.aes = FALSE) +
  scale_fill_manual(values = c("正" = BLUE, "負" = RED), guide = "none") +
  scale_x_continuous(breaks = seq(2000, 2023, 3)) +
  scale_y_continuous(expand = expansion(mult = c(0.22, 0.26))) +
  labs(title = "報告された数値は、ほぼ2010年の寄与でできている",
       subtitle = expression(paste("年別の寄与 ", italic(w[t]), " × ", italic(hat(delta)[t]),
                                   "（合計は主項 +0.00124、残りは汚染項）。%はプール係数 +0.00158 に対する比")),
       x = NULL, y = NULL) + thm
ggsave(file.path(OUT, "fig_t22_year_contrib.png"), p1b,
       width = 11, height = 4.1, dpi = 200, bg = SURF)

# =============================================================================
# 図2：用量ビン（観測数・重み・係数の3段）
# =============================================================================
bn <- grab("hb")
cnt <- s[, .(n = .N), by = hb][order(hb)]
cnt[, lev := as.character(hb)]
bn <- merge(cnt[, .(lev, n)], bn, by = "lev", all.x = TRUE)
bn[, lev := factor(lev, levels = LAB)]
setorder(bn, lev)
bn[, w := ifelse(is.na(w), 0, w)]

pnl <- rbindlist(list(
  bn[, .(lev, panel = "① 観測数（曝露の分布）", v = n, lo = NA_real_, hi = NA_real_)],
  bn[, .(lev, panel = "② 重み w（合計 1）",      v = w, lo = NA_real_, hi = NA_real_)],
  bn[, .(lev, panel = "③ ビン別の係数（95% CI）", v = coef, lo = coef-1.96*se, hi = coef+1.96*se)]
))
pnl[, panel := factor(panel, levels = c("① 観測数（曝露の分布）","② 重み w（合計 1）","③ ビン別の係数（95% CI）"))]
pnl[, sign := ifelse(is.na(v) | v >= 0, "正", "負")]
pnl[panel == "① 観測数（曝露の分布）", sign := "量"]
ann <- data.table(
  panel = factor(c("① 観測数（曝露の分布）","② 重み w（合計 1）","③ ビン別の係数（95% CI）"),
                 levels = levels(pnl$panel)),
  lev = factor(c("0日","11日+","1–2日"), levels = LAB),
  v  = c(1702, 0.97, 0.0045),
  hj = c(0, 1, 0),
  vj = c(-0.8, -0.8, 0.5),
  txt = c("ゼロが 37.1%", "重みの 97%", "低用量は負"))

p2 <- ggplot(pnl, aes(lev, v, fill = sign)) +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.4) +
  geom_col(width = 0.62, na.rm = TRUE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.14,
                colour = INK2, linewidth = 0.45, na.rm = TRUE) +
  geom_text(data = ann, aes(x = lev, y = v, label = txt, hjust = hj, vjust = vj),
            colour = INK, size = 4.3, family = FONT, fontface = "bold", inherit.aes = FALSE) +
  scale_fill_manual(values = c("正" = BLUE, "負" = RED, "量" = BLUE), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.22))) +
  facet_wrap(~panel, nrow = 1, scales = "free_y") +
  labs(title = "質量は低用量に、重みは高用量に、係数は低用量で負",
       subtitle = "曝露ビン別。観測は低用量に集まるが、プール係数の重みは 11日以上のビンに乗る",
       x = "登熟期の 35℃ 以上の日数", y = NULL) + thm +
  theme(panel.spacing = unit(1.4, "lines"))
ggsave(file.path(OUT, "fig_t22_dose.png"), p2,
       width = 11, height = 4.3, dpi = 200, bg = SURF)

# =============================================================================
# 図3：delta(h) のプロファイル（二次仕様）
# =============================================================================
q <- feols(as.formula(paste("log_yield ~ h + h2 + D + D2 + G + G2 + F_ + F2 +",
  paste(c(LEV,CTRL), collapse=" + "), "| city_id + year")),
  s, cluster=~city_id, fixef.rm="none", ssc=ssc(K.fixef="full"))
b1 <- coef(q)["D"]; b2 <- coef(q)["D2"]; V <- vcov(q); ii <- match(c("D","D2"), names(coef(q)))
hs <- -b1/(2*b2)
gr <- data.table(h = seq(0, 25, 0.25))
gr[, est := b1 + 2*b2*h]
gr[, se := sqrt(vapply(h, function(x) { g <- c(1, 2*x); as.numeric(t(g) %*% V[ii,ii] %*% g) }, 0))]
gr[, `:=`(lo = est-1.96*se, hi = est+1.96*se)]

p3 <- ggplot(gr, aes(h, est)) +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.5) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = BLUE, alpha = 0.14) +
  geom_line(colour = BLUE, linewidth = 0.9) +
  geom_vline(xintercept = hs, colour = RED, linetype = "22", linewidth = 0.6) +
  annotate("text", x = hs + 0.5, y = min(gr$lo), hjust = 0, vjust = -0.2,
           label = sprintf("符号反転 %.2f日\n（標本平均 3.09日）", hs),
           colour = RED, size = 4.3, family = FONT, fontface = "bold") +
  annotate("point", x = 9.67, y = b1 + 2*b2*9.67, colour = BLUE, size = 3.2) +
  annotate("text", x = 10.3, y = b1 + 2*b2*9.67, hjust = 0, vjust = -0.9,
           label = "2010年平均 9.67日", colour = INK2, size = 4.1, family = FONT) +
  labs(title = "交差項は用量に依存し、5.62日で符号が変わる",
       subtitle = "二次仕様 δ(h) = -0.00273 + 0.000486h と 95% CI",
       x = "登熟期の 35℃ 以上の日数 h", y = "δ(h)") + thm
ggsave(file.path(OUT, "fig_t22_delta_h.png"), p3,
       width = 9.6, height = 4.0, dpi = 200, bg = SURF)

# =============================================================================
# 図4：曝露指標の分布（ゼロ過剰）
# =============================================================================
hh <- s[, .(n = .N), by = h][order(h)]
p4 <- ggplot(hh, aes(h, n)) +
  geom_col(width = 0.78, fill = BLUE) +
  annotate("text", x = 1.2, y = max(hh$n), hjust = 0, vjust = 1,
           label = sprintf("ゼロが %.1f%%（%d / %d 観測）\n中央値 1日・平均 3.09日",
                           100*mean(s$h == 0), sum(s$h == 0), nrow(s)),
           colour = INK, size = 4.5, family = FONT, fontface = "bold") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "曝露指標はゼロ過剰で、閾値の選択がその比率を決める",
       subtitle = "登熟期の 35℃ 以上の日数（n = 4,584）。33℃ なら 9.6%、34℃ なら 20.1%",
       x = "35℃ 以上の日数", y = "観測数") + thm
ggsave(file.path(OUT, "fig_t22_hd35_hist.png"), p4,
       width = 9.6, height = 3.6, dpi = 200, bg = SURF)

cat("出力:\n"); for (f in c("fig_t22_year_weights","fig_t22_year_contrib","fig_t22_dose","fig_t22_delta_h","fig_t22_hd35_hist"))
  cat(sprintf("  %s/%s.png\n", OUT, f))
cat(sprintf("\n確認: h* = %.4f, delta(0) = %+.6f, delta(15) = %+.6f\n", hs, b1, b1+2*b2*15))
print(bn[, .(lev, n, w = round(w,4), coef = round(coef,6), se = round(se,6))], row.names = FALSE)

# =============================================================================
# 図5：3つの飽和軸での帰属の比較（主項 / 海岸 / その他）
#   カテゴリ配色は dataviz の既定カテゴリカル slot 1-3（validator 通過：
#   worst adjacent CVD dE 9.2 / normal dE 27.6, surface #ffffff）
#   aqua は対サーフェス 2.82:1 で relief 必要 → 全棒に直接ラベル
# =============================================================================
CAT1 <- "#2a78d6"; CAT2 <- "#eb6834"; CAT3 <- "#1baf7a"

sm <- fread(DEC_S, encoding = "UTF-8")
sm <- sm[vcov == "cluster_city"]
AX <- c(year = "年で飽和（24水準）", hb = "用量で飽和（4水準）", cell = "年×用量で飽和（77水準）")
cmp <- rbindlist(lapply(c("year","hb","cell"), function(b) {
  r <- sm[by == b]
  data.table(axis = AX[[b]],
             cat = c("主項\n（知りたい量）", "海岸との交互作用\n（汚染）", "その他の汚染\n（高温主効果＋森林）"),
             v = c(r$main_pct, r$contam_G_pct, r$contam_h_pct + r$contam_F__pct))
}))
cmp[, axis := factor(axis, levels = unname(AX))]
cmp[, cat := factor(cat, levels = unique(cat))]

p5 <- ggplot(cmp, aes(cat, v, fill = axis)) +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.5) +
  geom_col(width = 0.72, position = position_dodge(width = 0.78)) +
  geom_text(aes(label = sprintf("%+.1f%%", v),
                vjust = ifelse(v >= 0, -0.45, 1.35)),
            position = position_dodge(width = 0.78),
            colour = INK, size = 4.1, family = FONT, fontface = "bold") +
  scale_fill_manual(values = setNames(c(CAT1, CAT2, CAT3), unname(AX)), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.16, 0.20)),
                     labels = function(x) paste0(x, "%")) +
  labs(title = "プール係数は +0.00158 のまま。動くのは帰属のほう",
       subtitle = "飽和の軸ごとの分解。各軸とも4項の合計は 100%（= プール係数）。海岸への帰属は +28.2% から -3.1% まで動く",
       x = NULL, y = NULL) + thm +
  theme(legend.position = "top", legend.justification = "left",
        legend.text = element_text(colour = INK2, size = 13),
        legend.margin = margin(0, 0, 2, 0),
        axis.text.x = element_text(colour = INK, size = 13, lineheight = 0.95))
ggsave(file.path(OUT, "fig_t22_axis_compare.png"), p5,
       width = 11, height = 4.0, dpi = 200, bg = SURF)

# =============================================================================
# 図6：年 × 用量セルの寄与ヒートマップ
# =============================================================================
BLAB <- c(b1_2 = "1–2日", b3_5 = "3–5日", b6_10 = "6–10日", b11p = "11日+")
cl <- fread(DEC_L, encoding = "UTF-8")[by == "cell"]
cl[, `:=`(yr = as.integer(sub("_.*$", "", lev)), bcode = sub("^[0-9]+_", "", lev))]
cl[, bin := factor(BLAB[bcode], levels = BLAB)]
grid <- CJ(yr = years, bin = factor(BLAB, levels = BLAB))
hm <- merge(grid, cl[, .(yr, bin, share, n)], by = c("yr","bin"), all.x = TRUE)
LIM <- max(abs(hm$share), na.rm = TRUE)
top <- hm[!is.na(share)][order(-abs(share))][1:2]
top[, lab := sprintf("%+.1f", share)]

p6 <- ggplot(hm, aes(yr, bin, fill = share)) +
  geom_tile(colour = "#dedcd5", linewidth = 0.4) +
  geom_point(data = hm[!is.na(n) & n < 10], aes(yr, bin),
             shape = 4, size = 1.5, stroke = 0.7, colour = INK2, inherit.aes = FALSE) +
  geom_text(data = top, aes(yr, bin, label = lab), colour = "#ffffff",
            size = 3.2, family = FONT, fontface = "bold", inherit.aes = FALSE) +
  scale_fill_gradient2(low = RED, mid = "#ffffff", high = BLUE, midpoint = 0,
                       limits = c(-LIM, LIM), na.value = "#ebe9e3",
                       name = NULL,
                       labels = function(x) paste0(x, "%"),
                       guide = guide_colourbar(barwidth = 11, barheight = 0.5, ticks = FALSE)) +
  scale_x_continuous(breaks = seq(2000, 2023, 3), expand = c(0, 0)) +
  labs(title = "77セルのうち 2セルで、主項のほぼ全量が決まる",
       subtitle = "年×用量セル別の寄与（プール係数比 %）。合計は主項 +80.7%。灰色は観測のないセル、× 印は観測10未満（77中11）",
       x = NULL, y = NULL) + thm +
  theme(legend.position = "top", legend.justification = "left",
        legend.title = element_text(colour = MUTED, size = 12),
        legend.text = element_text(colour = INK2, size = 11),
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(colour = INK, size = 13))
ggsave(file.path(OUT, "fig_t22_cell_heatmap.png"), p6,
       width = 11, height = 4.3, dpi = 200, bg = SURF)

cat(sprintf("\n追加出力:\n  %s/fig_t22_axis_compare.png\n  %s/fig_t22_cell_heatmap.png\n", OUT, OUT))
print(cmp)
