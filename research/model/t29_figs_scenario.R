# =============================================================================
# T29: 進捗報告④（research/slides/research_plan4.md）の Part III 用の図
#
# 実行はリポジトリルート(Yield_Climate/)から:
#   "C:/Program Files/R/R-4.4.3/bin/Rscript.exe" research/model/t29_figs_scenario.R
#
# 先に t23_scenario_target.R → t27_spline.R → t28_bin_sensitivity.R を実行して
# おくこと。**本スクリプトは推定を一切しない。既存の CSV を読んで描くだけ**で、
# 数値は t27/t28 の出力そのものである（図と本文の数値がずれないようにするため）。
#
# 入力 : research/model/output/t27_theta.csv        （5スペック × 3Q × 3Δ）
#        research/model/output/t27_funcform_gap.csv （3項分解 × 3形 × 3Q）
#        research/model/output/t28_theta.csv        （+ 切り方3通り）
#        research/model/output/t28_funcform_gap.csv （+ 切り方3通り）
# 出力 : research/slides/figs/ に4枚
#        fig_t23_qinv.png     ... スライド12（線形プールは Q を区別できない）
#        fig_t23_scenario.png ... スライド13（Δ に対する予測収量変化）
#        fig_t23_gap.png      ... スライド14（集約の誤り vs 関数形の誤り）
#        fig_t28_sens.png     ... スライド15（関数形と切り方の感度）
#
# 配色は t22_figs.R と同じ（dataviz の既定パレット）
# =============================================================================

suppressMessages({ library(data.table); library(ggplot2) })

ROOT <- if (dir.exists("research/model")) "." else "Yield_Climate"
IN   <- file.path(ROOT, "research/model/output")
OUT  <- file.path(ROOT, "research/slides/figs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

BLUE <- "#2a78d6"; RED <- "#e34948"
INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRID <- "#e1e0d9"; BASE <- "#c3c2b7"; SURF <- "#ffffff"
FONT <- "Yu Gothic"

# スライドの本文が 24–26px なので、図中の文字も大きめに取る
thm <- theme_minimal(base_family = FONT, base_size = 19) +
  theme(
    plot.background  = element_rect(fill = SURF, colour = NA),
    panel.background = element_rect(fill = SURF, colour = NA),
    panel.grid.major.y = element_line(colour = GRID, linewidth = 0.35),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.line.x  = element_line(colour = BASE, linewidth = 0.5),
    axis.ticks   = element_blank(),
    axis.text    = element_text(colour = INK2, size = 18),
    axis.title   = element_text(colour = MUTED, size = 17),
    plot.title    = element_text(colour = INK,  size = 24, face = "bold", hjust = 0),
    plot.subtitle = element_text(colour = INK2, size = 18, hjust = 0),
    strip.text    = element_text(colour = INK,  size = 19, face = "bold", hjust = 0.5),
    legend.position = "top",
    legend.title  = element_blank(),
    legend.text   = element_text(colour = INK2, size = 18),
    plot.margin   = margin(10, 16, 6, 10)
  )

rd <- function(f) fread(file.path(IN, f), encoding = "UTF-8")
sv <- function(p, nm, w, h) {
  ggsave(file.path(OUT, nm), p, width = w, height = h, dpi = 200, bg = SURF)
  cat(sprintf("  -> %s (%.1f x %.1f in)\n", file.path(OUT, nm), w, h))
}

QLAB <- c(Q_hist = "Q_hist\n(全標本 3.09日)",
          Q_2010 = "Q_2010\n(9.67日)",
          Q_top5 = "Q_top5\n(7.33日)")
# 「用量の測り方」のラベル。pool/year は用量の形を持たない基準線
SLAB <- c(pool = "線形プール", year = "年飽和(h線形)",
          bin = "用量ビン", quad = "二次", spl = "スプライン")
SCOL <- c("線形プール" = "#0b0b0b", "年飽和(h線形)" = MUTED,
          "用量ビン" = RED, "二次" = BLUE, "スプライン" = "#2e8b57")
pc <- function(x) 100 * x          # 対数収量 -> %

# =============================================================================
# 図1（スライド12）線形プールは Q を区別できない
# =============================================================================
th <- rd("t27_theta.csv")
d1 <- th[Delta == 3 & key_ %in% names(SLAB)]
d1[, sp := factor(SLAB[key_], levels = SLAB)]
d1[, Ql := factor(QLAB[Q], levels = QLAB)]
# 各スペックの Q 間の幅（%pt）
rng <- d1[, .(lo = min(theta), hi = max(theta),
              wid = pc(max(theta) - min(theta))), by = sp]
rng[, lab := sprintf("幅 %.3f %%pt", wid)]

p1 <- ggplot(d1, aes(x = sp, y = pc(theta), colour = sp)) +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.5) +
  geom_linerange(data = rng, aes(x = sp, ymin = pc(lo), ymax = pc(hi)),
                 inherit.aes = FALSE, colour = GRID, linewidth = 7) +
  geom_point(aes(shape = Ql), size = 5, stroke = 1.1) +
  geom_text(data = rng, aes(x = sp, y = pc(hi) + 0.055, label = lab),
            inherit.aes = FALSE, family = FONT, size = 6.0, colour = INK,
            fontface = "bold") +
  scale_colour_manual(values = SCOL, guide = "none") +
  scale_shape_manual(values = c(16, 17, 15)) +
  labs(title = "線形プールだけが「誰について問うか」に反応しない",
       subtitle = expression(paste(theta[Q], "(", Delta, "=3) ：HD35 が +3日のときの予測対数収量変化。点は3つの ", Q)),
       x = NULL, y = "予測収量変化（%）") +
  thm
sv(p1, "fig_t23_qinv.png", 11.5, 5.2)

# =============================================================================
# 図2（スライド13）Δ に対する予測収量変化（関数形で食い違う）
# =============================================================================
d2 <- th[key_ %in% names(SLAB)]
z  <- CJ(Q = unique(d2$Q), key_ = names(SLAB), Delta = 0L)   # 原点を足す
z[, `:=`(theta = 0, se = 0, lo = 0, hi = 0)]
d2 <- rbind(d2[, .(Q, Delta, key_, theta, lo, hi)],
            z[, .(Q, Delta, key_, theta, lo, hi)])
d2[, sp := factor(SLAB[key_], levels = SLAB)]
d2[, Ql := factor(QLAB[Q], levels = QLAB)]

p2 <- ggplot(d2, aes(x = Delta, y = pc(theta), colour = sp, group = sp)) +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.5) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.6) +
  geom_errorbar(data = d2[Delta == 3], aes(ymin = pc(lo), ymax = pc(hi)),
                width = 0.16, linewidth = 0.8) +
  facet_wrap(~ Ql, nrow = 1) +
  scale_colour_manual(values = SCOL) +
  scale_x_continuous(breaks = sort(unique(d2$Delta))) +
  labs(title = "同じシナリオでも、用量の測り方で被害評価が食い違う",
       subtitle = "HD35 を +Δ 日したときの予測対数収量変化と 95% CI（Δ=3 のみ）",
       x = "高温日数の増分 Δ（日）", y = "予測収量変化（%）") +
  thm
sv(p2, "fig_t23_scenario.png", 12.0, 5.6)

# =============================================================================
# 図3（スライド14）総誤差 = 集約の誤り + 関数形の誤り
# =============================================================================
g <- rd("t27_funcform_gap.csv")
JL <- c(bin = "用量ビン", quad = "二次", spl = "スプライン")
g[, 形 := factor(JL[用量], levels = JL)]
g[, Ql := factor(QLAB[Q], levels = QLAB)]
# 集約の誤りは用量スペックに依らないので1本だけ残す
agg <- unique(g[項 == "集約の誤り", .(Q, Ql, 値, lo, hi)])
agg[, 項目 := "第1項 年別異質性を入れた差"]
ffd <- g[項 == "関数形の誤り", .(Q, Ql, 形, 値, lo, hi)]
ffd[, 項目 := paste0("第2項 モデル間残差（", 形, "）")]
d3 <- rbind(agg[, .(Ql, 項目, 値, lo, hi)], ffd[, .(Ql, 項目, 値, lo, hi)])
LV <- c("第1項 年別異質性を入れた差", paste0("第2項 モデル間残差（", JL, "）"))
d3[, 項目 := factor(項目, levels = rev(LV))]
d3[, 有意 := ifelse(lo > 0 | hi < 0, "95% CI がゼロを含まない", "含む")]

p3 <- ggplot(d3, aes(x = pc(値), y = 項目, colour = 有意)) +
  geom_vline(xintercept = 0, colour = BASE, linewidth = 0.6) +
  geom_errorbarh(aes(xmin = pc(lo), xmax = pc(hi)), height = 0.22,
                 linewidth = 0.9) +
  geom_point(size = 3.6) +
  facet_wrap(~ Ql, nrow = 1) +
  scale_colour_manual(values = c("95% CI がゼロを含まない" = RED, "含む" = MUTED)) +
  labs(title = "差を作るのは第1項ではなく第2項 —— 集約の仕方は評価を動かさない",
       subtitle = "総差 = 第1項 年別異質性を入れた差 ＋ 第2項 残りのモデル間残差。点推定と 95% CI",
       x = "予測収量変化の差（%pt）", y = NULL) +
  thm + theme(panel.grid.major.y = element_blank(),
              panel.grid.major.x = element_line(colour = GRID, linewidth = 0.35))
sv(p3, "fig_t23_gap.png", 12.0, 5.4)

# =============================================================================
# 図4（スライド15）非線形の存在は頑健。形状の識別は切り方で動く
# =============================================================================
t28 <- rd("t28_theta.csv")
d4 <- t28[Delta == 3 & key_ %in% c("bin", "quad", "spl")]
d4[, 形 := factor(JL[key_], levels = JL)]
d4[, Ql := factor(QLAB[Q], levels = QLAB)]
KLAB <- c(A = "A 現行", B = "B 粗い", D = "D ずらし")
d4[, 切 := factor(KLAB[切り方], levels = KLAB)]
# 関数形の幅（3形の max-min）と切り方の幅（3通りの max-min）を同じ軸で比べる
w_form <- d4[, .(w = pc(max(theta) - min(theta))), by = .(Q, 切り方)][
  , .(種類 = "関数形の選択", lo = min(w), hi = max(w))]
w_cut  <- d4[, .(w = pc(max(theta) - min(theta))), by = .(Q, key_)][
  , .(種類 = "ビンの切り方", lo = min(w), hi = max(w))]
cat(sprintf("  関数形の幅 %.3f-%.3f %%pt ／ 切り方の幅 %.3f-%.3f %%pt\n",
            w_form$lo, w_form$hi, w_cut$lo, w_cut$hi))

p4 <- ggplot(d4, aes(x = 切, y = pc(theta), colour = 形, group = 形)) +
  geom_hline(yintercept = 0, colour = BASE, linewidth = 0.5) +
  geom_line(aes(group = interaction(形)), linewidth = 1.0, alpha = 0.55) +
  geom_point(size = 4.2) +
  facet_wrap(~ Ql, nrow = 1) +
  scale_colour_manual(values = SCOL[JL]) +
  labs(title = "形の違い（縦の開き）が、切り方の違い（横の動き）より大きい",
       subtitle = expression(paste(theta[Q], "(", Delta,
                                   "=3)。A 0/1-2/3-5/6-10/11+　B 0/1-5/6+　D 0/1-3/4-7/8-14/15+。二次は切り方に依らない")),
       x = "用量ビンの切り方", y = "予測収量変化（%）") +
  thm
sv(p4, "fig_t28_sens.png", 12.0, 5.6)

cat("\n完了。\n")
