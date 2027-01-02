# -*- coding: utf-8 -*-
"""卒論の図3枚を research/model/output の CSV から描く。

出力先は paper/figures/。本文にはまだ貼っていない。

作図の方針（`chapter_logic/README.md` §2 ＝ `261102_outline.md` §10 の規律）
  - 系列の識別は線種と直接ラベルで行い、色には持たせない
    （印刷・白黒・色覚のいずれでも読める。図2だけは四分位が収束して端が
      分離しないので凡例を使う）
  - 用量反応曲線には修飾変数の評価点を必ず図中に書く
  - 有意性は「非有意＝不在」と読ませないため、図1は |t| >= 1.96 の区間を
    線の太さで示し、標本がどこにあるか（下段の支持度）を併置する
  - 「線形プール」は報告式であって本番スペック R3 ではない、と図1に書く
  - 2つの反転点（d2m/dhdc は 5.62日、d[m(h)-m(0)]/dc は 10〜11日台）を
    混同しない。図1が描くのは前者の積分、図2が見せるのは後者である

実行：
  python -I make_figures.py
"""
import csv
import io
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "model", "output")
MINUS = "\u2212"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["CMU Serif", "Latin Modern Roman", "DejaVu Serif"],
    "mathtext.fontset": "cm",
    "font.size": 8.5,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.unicode_minus": True,
    "pdf.fonttype": 42,
})

# 形 → (英語名, 線種, 濃さ)。線種だけで4形が分かる
FORMS = {
    "線形プール（報告式）": ("Linear pooled", "-", 0.00),
    "二次":                 ("Quadratic",     (0, (5, 2)), 0.30),
    "用量ビン":             ("Dose bins",     (0, (6, 2, 1, 2)), 0.42),
    "スプライン":           ("Spline",        (0, (1, 1.6)), 0.12),
}
ORDER = ["線形プール（報告式）", "二次", "用量ビン", "スプライン"]

NOTE = dict(fontsize=7.0, color="0.32", linespacing=1.45, ha="left", va="bottom")


def read(name):
    with io.open(os.path.join(OUT, name), encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def grid(ax):
    ax.yaxis.grid(True, color="0.87", linewidth=0.4)
    ax.set_axisbelow(True)


def signed(v, nd=3, unit=""):
    s = ("%+.*f" % (nd, v)).replace("-", MINUS)
    return s + unit


# =====================================================================
# 図1（§6.2.5）4形の用量反応曲線
# =====================================================================
def fig_funcform():
    rows = [r for r in read("t30_curve.csv") if r["評価点"] == "標本平均"]
    sup = read("t30_support.csv")

    fig, (ax, axs) = plt.subplots(
        2, 1, figsize=(5.3, 4.35), sharex=True,
        gridspec_kw={"height_ratios": [4.0, 0.95], "hspace": 0.13},
    )

    for key in ORDER:
        lab, ls, shade = FORMS[key]
        d = sorted([r for r in rows if r["形"] == key], key=lambda r: float(r["h"]))
        h = [float(r["h"]) for r in d]
        y = [float(r["est"]) * 100 for r in d]
        # |t| >= 1.96 の区間を下敷きの太線で示す
        seg_h, seg_y = [], []
        for r, hh, yy in zip(d, h, y):
            t = num(r["t"])
            if t is not None and abs(t) >= 1.96:
                seg_h.append(hh)
                seg_y.append(yy)
            else:
                if len(seg_h) > 1:
                    ax.plot(seg_h, seg_y, ls="-", lw=2.6, color="0.78",
                            solid_capstyle="butt", zorder=1)
                seg_h, seg_y = [], []
        if len(seg_h) > 1:
            ax.plot(seg_h, seg_y, ls="-", lw=2.6, color="0.78",
                    solid_capstyle="butt", zorder=1)
        ax.plot(h, y, ls=ls, lw=1.0, color=str(shade), zorder=3)
        ax.annotate(lab, xy=(h[-1], y[-1]), xytext=(4, 0),
                    textcoords="offset points", va="center", ha="left",
                    fontsize=8, color=str(shade))

    ax.axhline(0, color="0.45", lw=0.5)
    grid(ax)
    ax.set_ylabel("$m(h)-m(0)$  (% of yield)")
    ax.set_xlim(0, 20)
    ax.set_title(
        "The damage function under four functional forms\n"
        "Evaluated at the sample mean of the consolidation rate, $c = 0.3671$",
        loc="left", fontsize=9, linespacing=1.4)

    hs = [float(r["h"]) for r in sup]
    ss = [float(r["標本比"]) * 100 for r in sup]
    axs.bar(hs, ss, width=0.7, color="0.78", linewidth=0)
    axs.set_ylabel("Share of\nsample (%)", fontsize=7.5, linespacing=1.25)
    axs.set_xlabel("Days with a daily maximum of 35 $^\\circ$C or above, $h$")
    axs.xaxis.set_major_locator(MultipleLocator(2))
    axs.set_xlim(0, 20)
    grid(axs)

    fig.subplots_adjust(left=0.125, right=0.795, top=0.865, bottom=0.255)
    fig.text(0.015, 0.015,
             "The grey underlay marks the stretches where $|t| \\geq 1.96$. The lower panel "
             "gives the share of the sample at\n"
             "each level of exposure, so that the curves are read against the support: "
             "beyond 15 days each level holds\n"
             "under 1.6 per cent of the observations. \"Linear pooled\" is the reported form, "
             "not the reporting\n"
             "specification R3, which gives a separate slope to every year and so cannot be "
             "drawn as one curve.",
             **NOTE)
    fig.savefig(os.path.join(HERE, "fig_funcform.pdf"))
    plt.close(fig)
    return "fig_funcform.pdf"


# =====================================================================
# 図2（§7.1.1）整備率四分位ごとの被害関数
# =====================================================================
def fig_quartile():
    rows = read("t31_quartile.csv")
    dfn = {r["cq"]: r for r in read("t31_quartile_def.csv")}

    qs = sorted({r["cq"] for r in rows})
    qstyle = {"1": ((0, (1, 1.6)), 0.55), "2": ((0, (6, 2, 1, 2)), 0.42),
              "3": ((0, (5, 2)), 0.26), "4": ("-", 0.00)}
    qlab = {q: "$Q_%s$, $\\bar c = %.3f$" % (q, float(dfn[q]["c平均"])) for q in qs}

    fig, axes = plt.subplots(2, 2, figsize=(5.4, 5.3), sharex=True, sharey=True)
    for ax, key in zip(axes.ravel(), ORDER):
        lab = FORMS[key][0]
        at11 = {}
        for q in qs:
            d = sorted([r for r in rows if r["形"] == key and r["cq"] == q],
                       key=lambda r: float(r["h"]))
            h = [float(r["h"]) for r in d]
            y = [float(r["est"]) * 100 for r in d]
            ls, shade = qstyle[q]
            ax.plot(h, y, ls=ls, lw=1.0, color=str(shade))
            for hh, yy in zip(h, y):
                if abs(hh - 11) < 1e-9:
                    at11[q] = yy
        ax.axvline(11, color="0.82", lw=0.5, ls=(0, (1, 2)), zorder=0)
        ax.axhline(0, color="0.45", lw=0.5)
        grid(ax)
        ax.set_title("%s\n$Q_4-Q_1$ at $h=11$:  %s pp"
                     % (lab, signed(at11["4"] - at11["1"])),
                     loc="left", fontsize=8.5, linespacing=1.35)
        ax.set_xlim(0, 20)
        ax.xaxis.set_major_locator(MultipleLocator(5))

    for ax in axes[1]:
        ax.set_xlabel("Exposure $h$ (days)")
    for ax in axes[:, 0]:
        ax.set_ylabel("$m(h)-m(0)$  (%)")

    handles = [plt.Line2D([], [], ls=qstyle[q][0], lw=1.0, color=str(qstyle[q][1]),
                          label=qlab[q]) for q in qs]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 0.952), handlelength=2.6, columnspacing=1.5)
    fig.suptitle("The damage function by quartile of the consolidation rate",
                 x=0.015, y=0.982, ha="left", fontsize=9.5)
    fig.subplots_adjust(left=0.105, right=0.985, top=0.805, bottom=0.215,
                        hspace=0.40, wspace=0.12)
    fig.text(0.015, 0.015,
             "The dotted vertical is $h = 11$. The reported form puts the top and bottom "
             "quartiles 1.5 percentage points\n"
             "apart there; the two flexible forms put them within 0.13 of each other. "
             "The quartiles are groups of\n"
             "municipalities, not a treatment: $Q_1$ is 54 municipalities with a group mean "
             "of 0.002, which is not \"no\n"
             "consolidation\".",
             **NOTE)
    fig.savefig(os.path.join(HERE, "fig_quartile.pdf"))
    plt.close(fig)
    return "fig_quartile.pdf"


# =====================================================================
# 図3（§7.1.1）theta_Q の幾何：落差ゼロの床
# =====================================================================
def fig_geometry():
    rows = [r for r in read("t32_rise.csv") if r["Delta"] == "3"]
    stuck = {r["Q"]: r for r in read("t32_stuck.csv")}

    HMAX = 17
    fig, ax = plt.subplots(figsize=(3.9, 3.0))
    for key in ORDER:
        lab, ls, shade = FORMS[key]
        d = sorted([r for r in rows if r["形"] == key and float(r["h"]) <= HMAX],
                   key=lambda r: float(r["h"]))
        h = [float(r["h"]) for r in d]
        y = [float(r["est"]) * 100 for r in d]
        ax.plot(h, y, ls=ls, lw=1.0, color=str(shade))
        ax.annotate(lab, xy=(h[-1], y[-1]), xytext=(3, 0),
                    textcoords="offset points", va="center", ha="left",
                    fontsize=7.4, color=str(shade))

    ax.axhline(0, color="0.25", lw=0.8)
    ax.annotate("zero-drop floor", xy=(4.2, 0), xytext=(0, 4),
                textcoords="offset points", ha="center", fontsize=7.2, color="0.25")
    grid(ax)
    ax.set_xlim(0, HMAX)
    ax.xaxis.set_major_locator(MultipleLocator(4))
    ax.set_xlabel("Starting exposure $h$ (days)")
    ax.set_ylabel("$m(h+3)-m(h)$  (%)")
    ax.set_title("The drop over a three-day rise", loc="left", fontsize=8.5)

    fig.subplots_adjust(left=0.165, right=0.735, top=0.915, bottom=0.34)
    fig.text(0.015, 0.015,
             "Under the dose-bin form the drop is zero wherever $h$ and\n"
             "$h+3$ fall in one bin. Under $Q_{2010}$ that is %.1f per cent of the\n"
             "cross-section, of which %.1f per cent sits inside the top bin."
             % (float(stuck["Q_2010"]["動かない比率"]) * 100,
                float(stuck["Q_2010"]["b11p内に留まる_標本比"]) * 100),
             **NOTE)
    fig.savefig(os.path.join(HERE, "fig_geometry.pdf"))
    plt.close(fig)
    return "fig_geometry.pdf"


# =====================================================================
# 図4（§6.2.1）年ごとの暑さ・重み・寄与
# =====================================================================
def fig_weights():
    rows = [r for r in read("s4_by_year.csv") if r["spec"].startswith("L.")]
    by = {}
    for r in rows:                       # 同じ年が複数行あるので年で畳む
        by[r["year"]] = r
    d = sorted(by.values(), key=lambda r: r["year"])

    yr = [int(r["year"]) for r in d]
    w = [float(r["omega"]) for r in d]
    sh = [float(r["share"]) for r in d]

    # 上段の暑さ。重みがどこから来るかを示す前提
    hm = {int(r["year"]): float(r["obs_HD35"]) for r in read("s5_1_year_means.csv")}
    h = [hm[t] for t in yr]

    MARK = (2010, 2015, 2023)

    fig, (a0, a1, a2) = plt.subplots(
        3, 1, figsize=(5.6, 6.05), sharex=True,
        gridspec_kw={"height_ratios": [0.85, 0.85, 1.15], "hspace": 0.18},
    )

    def bars(ax, vals):
        for x, v in zip(yr, vals):
            if v >= 0:
                ax.bar(x, v, width=0.72, facecolor="0.28",
                       edgecolor="0.28", linewidth=0.5, zorder=3)
            else:
                ax.bar(x, v, width=0.72, facecolor="white",
                       edgecolor="0.28", linewidth=0.7, zorder=3)
        ax.axhline(0, color="0.35", lw=0.6, zorder=4)
        grid(ax)

    # 目で縦に追う3年に薄い帯を敷く（3段をつなぐ）
    for ax in (a0, a1, a2):
        for t in MARK:
            ax.axvspan(t - 0.5, t + 0.5, facecolor="0.93",
                       edgecolor="none", zorder=0)

    bars(a0, h)
    bars(a1, w)
    bars(a2, sh)                         # share はすでに％

    a0.set_ylim(0, 11.6)
    a1.set_ylim(-0.035, 0.315)
    a2.set_ylim(-34, 96)
    a0.set_ylabel("Exposure\n(mean days)", linespacing=1.35)
    a1.set_ylabel("Weight\n$\\omega_{D,t}$", linespacing=1.35)
    a2.set_ylabel("Contribution\n(% of the pooled value)", linespacing=1.35)
    a0.yaxis.set_major_locator(MultipleLocator(5))
    a1.yaxis.set_major_locator(MultipleLocator(0.1))
    a2.yaxis.set_major_locator(MultipleLocator(25))

    for t in MARK:                       # 年だけ。数値は軸が持つ
        a0.annotate(str(t), xy=(t, 11.3), ha="center", va="top",
                    fontsize=7.6, color="0.1")

    a2.set_xlim(1999.2, 2023.8)
    a2.xaxis.set_major_locator(MultipleLocator(5))
    a2.set_xlabel("Year")
    a0.set_title("Where the reported coefficient comes from", loc="left", fontsize=9)

    fig.subplots_adjust(left=0.175, right=0.985, top=0.93, bottom=0.345)
    fig.text(0.015, 0.015,
             "The top panel is the exposure the weights are built from. 2010 and 2023 are the two hot years,\n"
             "9.7 and 9.5 days against 7.3 for the next, and they carry the two heaviest weights; the mean does\n"
             "not order the weights exactly, since a weight depends on the spread across municipalities once\n"
             "the other terms are projected out, not on the level. What separates 2010 from 2023 is the\n"
             "coefficient, not the exposure. A year's contribution is the product of its weight and its\n"
             "coefficient, so the lower two panels do not match: 2023 carries nearly the weight of 2010, 0.213\n"
             "against 0.273, and contributes an eighth as much. Open bars are negative; eight of the twenty-\n"
             "four weights are negative, all of them small. The contributions sum to the main term, 78.3 per\n"
             "cent, not to 100, because the three contamination terms are not in this figure. The size of the\n"
             "concentration is a dial, not a constant: the weight on 2010 is 0.091 under MET26.",
             **NOTE)
    fig.savefig(os.path.join(HERE, "fig_weights.pdf"))
    plt.close(fig)
    return "fig_weights.pdf"


if __name__ == "__main__":
    for f in (fig_funcform(), fig_quartile(), fig_geometry(), fig_weights()):
        print("wrote", f)
