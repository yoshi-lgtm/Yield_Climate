"""T5. consol30 の時間不変仮定の検証（2010年センサス vs 2020年センサス）。

動機
----
本番スペックは 2000-2023年の24年を使い、処置 `consol30` は 2010年センサスの
1時点で測って時間不変として扱っている。$\\omega_{2023}$ = 0.2130 は2番目に
重い重みなので、設計はすでに2023年に寄りかかっている。2010年から2020年の
あいだに整備率の市町村間の順位が大きく動いていれば、2015年以降の
$\\delta_t$ は測定誤差で減衰し、$\\omega$ 加重のプール値がそれを相続する。

なぜ順位相関か
--------------
2020年センサスの農業集落カードは田の区画規模別面積を2区分しか持たず、
本稿の `consol30` の分子が用いる「ほ区均平」の内訳を落としている。
したがって同じ定義での再構築はできない。必要なのは順位の安定性である。

列の対応と、2020年の2列目が実際には何か（2026年11月27日のレビューで確定）
---------------------------------------------------------------------------
  2010: 田（1ha以上）, 田（0．5～1．0ha）              ≡ 50a 以上
        田（0．3～0．5haほ区均平）, 田（0．3～0．5haその他）
        田（0．2～0．3haほ区均平）, 田（0．2～0．3haその他）
  2020: 田（50a以上）                                  ≡ 50a 以上
        田（30a程度以上～50a未満）                      ← **実際は 50a 未満の残り全体**

**2020年の2列目はラベルどおりの「30-50a 帯」ではない。** 本スクリプトの
`diagnose_2020_remainder()` が示すとおり、推定標本で 2010年の 50a 未満面積
188,034 に対し 2020年の当該列は 198,311（比 1.055）、`den_2010` との
Spearman は 0.977、`(50a以上 + 当該列)/den_2010` の中央値はほぼ 1 になる。
すなわち**この列は「50a 未満の田面積の残り全体」であり、2列の和は
`den_2010` とほぼ同じ構成概念**である。

この確定により2つのことが決まった。
  (1) 「30a 以上シェア」の年間比較は**構造的に総田面積シェアの比較に
      なってしまうので行わない**（旧 (A) は削除した。保留ではない）。
  (2) 逆に**2020年の自前の分母が作れる**：den_2020 = 50a以上 + 残り。
      これで分母の時点ずれを無くした比較ができる（本命の (B1)）。

比較する指標
------------
  (B1) 50a以上シェア・**各年の自前の分母**  ← **本命**
         2010: (1ha以上 + 0.5-1.0ha) / den_2010
         2020: 田(50a以上) / (田(50a以上) + 残り)
  (B2) 50a以上シェア・分母を 2010 に固定（分母の時点ずれが残る対照）
  (B') 50a以上の面積そのもの（水準）

同一値ペアの除外（レビュー指摘1・2）
------------------------------------
**2020年センサスは、再調査されなかった集落の「整備状況」項目を
繰り越していると見られる。** 推定標本 193市町村のうち 50a以上面積が
2010年と2020年で**数値として完全に一致する**のが 102市町村（うち両年
ゼロが 69、正値で小数第2位まで一致が 33）ある。10年離れた2回のセンサスで
28% が小数第2位まで一致するのは独立な再測定としては考えにくい。

同一値ペアを含めた相関は**独立な再測定の証拠にならない**ので、本
スクリプトは**必ず「全体」と「同一値ペアを除外」の両方を出す**。見出しに
使うのは**除外後**である。

出力
----
  research/model/output/t5_consol30_compare.csv            市町村別
  research/model/output/t5_consol30_summary.csv            順位相関
  research/model/output/t5_consol30_quartile_transition.csv 四分位遷移
  research/model/output/t5_remainder_diagnosis.csv          2020年2列目の診断

実行は**リポジトリルート**から:
  python research/model/t5_consol30_time_invariance.py
標準出力に日本語を含むので Windows では CP932 で出る。UTF-8 で読むなら
  python research/model/t5_consol30_time_invariance.py | iconv -f CP932 -t UTF-8
"""

# %%
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

CONSOL_DIR = Path("Consolidation_data")
PANEL = Path("research/model/kanto_panel_2000_2023.csv")
OUT = Path("research/model/output")
OUT.mkdir(parents=True, exist_ok=True)

RNG = np.random.default_rng(20261127)
N_PERM = 4000

# 2010年センサス（GA0001_2014_2010_*.xlsx、列名は大文字）
SIZE_COLS_2010 = [
    "田（1ha以上）",
    "田（0．5～1．0ha）",
    "田（0．3～0．5haほ区均平）",
    "田（0．3～0．5haその他）",
    "田（0．2～0．3haほ区均平）",
    "田（0．2～0．3haその他）",
]
NUM_2010 = SIZE_COLS_2010[:3]   # 本稿の consol30 の分子（30-50a 帯にほ区均平条件つき）
N50_2010 = SIZE_COLS_2010[:2]   # 50a 以上
SUB50_2010 = SIZE_COLS_2010[2:]  # 50a 未満（2020年の2列目との対応を診断するのに使う）

# 2020年センサス（列名は小文字）
C50_2020 = "田（50a以上）"
CREST_2020 = "田（30a程度以上～50a未満）"   # 実際は 50a 未満の残り全体（docstring 参照）
DRAIN = "排水良好"                          # 両年に共通。単位の整合を確かめるのに使う


# %%
def _muni_totals(d, pref_c, city_c, kcity_c, rcom_c):
    """市町村計の行だけ残す。KCITY=='00' & RCOM=='000'、CITY=='000' は都県計なので除く。

    注意：元の xlsx は都県計・市町村計・旧市町村・集落の行が同じ列に混在している。
    したがって `df[col].sum()` は約4重計上になる。合計を引用するときは必ず
    このフィルタを通した後で取る（レビュー指摘4）。
    """
    for c, w in [(pref_c, 2), (city_c, 3), (kcity_c, 2), (rcom_c, 3)]:
        d[c] = d[c].astype(str).str.zfill(w)
    m = d[(d[kcity_c] == "00") & (d[rcom_c] == "000") & (d[city_c] != "000")].copy()
    m["city_id"] = (m[pref_c] + m[city_c]).astype(int)
    return m


def load_2010():
    paths = sorted(CONSOL_DIR.glob("GA0001_2014_2010_*.xlsx"))
    if len(paths) != 7:
        raise FileNotFoundError(
            f"2010年センサスは関東7都県の7ファイルを期待するが {len(paths)} 件: "
            f"{[p.name for p in paths]}")
    m = _muni_totals(pd.concat([pd.read_excel(p) for p in paths], ignore_index=True),
                     "PREF", "CITY", "KCITY", "RCOM")
    for c in SIZE_COLS_2010 + [DRAIN]:
        m[c] = pd.to_numeric(m[c], errors="coerce").fillna(0)
    m["den_2010"] = m[SIZE_COLS_2010].sum(axis=1)     # 0.2ha 以上の田面積
    m["num_2010"] = m[NUM_2010].sum(axis=1)           # 本稿の分子
    m["n50_2010"] = m[N50_2010].sum(axis=1)
    m["sub50_2010"] = m[SUB50_2010].sum(axis=1)
    m["drain_2010"] = m[DRAIN]
    m = m[m["den_2010"] > 0].copy()
    m["consol30"] = m["num_2010"] / m["den_2010"]
    m["share50_2010"] = m["n50_2010"] / m["den_2010"]
    cols = ["city_id", "den_2010", "num_2010", "n50_2010", "sub50_2010",
            "drain_2010", "consol30", "share50_2010"]
    out = m[cols].drop_duplicates("city_id")
    print(f"2010年センサス: {len(out)} 市町村（den > 0、{len(paths)} ファイル）")
    return out


def load_2020():
    """2020年センサス。千葉は GA0001_2015_2020_12.xlsx（列レイアウトは他県と一致）。

    千葉のファイルは glob に掛からないので明示的に足す。**無ければ落とす**
    （黙って6都県で走ると千葉の59市町村が消えるため。レビュー指摘7）。
    """
    paths = sorted(CONSOL_DIR.glob("GA0001_2020_2020_*.xlsx"))
    chiba = CONSOL_DIR / "GA0001_2015_2020_12.xlsx"
    if not chiba.exists():
        raise FileNotFoundError(
            f"千葉の2020年センサス {chiba} が無い。glob は 08/09/10/11/13/14 しか"
            "拾わないので、このまま走らせると千葉が黙って標本から消える。")
    paths.append(chiba)
    if len(paths) != 7:
        raise FileNotFoundError(
            f"2020年センサスは7ファイルを期待するが {len(paths)} 件: "
            f"{[p.name for p in paths]}")
    d = pd.concat([pd.read_excel(p) for p in paths], ignore_index=True)
    for c in [C50_2020, CREST_2020, DRAIN]:
        if c not in d.columns:
            raise KeyError(f"2020年センサスに想定列が無い: {c}")
    m = _muni_totals(d, "pref", "city", "kcity", "rcom")
    for c in [C50_2020, CREST_2020, DRAIN]:
        m[c] = pd.to_numeric(m[c], errors="coerce").fillna(0)
    m["n50_2020"] = m[C50_2020]
    m["rest_2020"] = m[CREST_2020]
    m["den_2020"] = m["n50_2020"] + m["rest_2020"]    # 自前の分母（docstring 参照）
    m["drain_2020"] = m[DRAIN]
    out = m[["city_id", "n50_2020", "rest_2020", "den_2020", "drain_2020"]]
    out = out.drop_duplicates("city_id")
    print(f"2020年センサス: {len(out)} 市町村（{len(paths)} ファイル）")
    return out


# %%
def diagnose_2020_remainder(ins):
    """2020年の「田（30a程度以上～50a未満）」が何なのかを数値で確定する。

    ラベルどおりの 30-50a 帯なら 2010年の「30-50a（ほ区均平＋その他）」に
    対応するはずだが、実際には 2010年の **50a 未満の全体**に対応する。
    """
    rows = []
    for lab, a, b in [
        ("2020年2列目 vs 2010年の30-50a帯のみ", ins["num_2010"] - ins["n50_2010"], ins["rest_2020"]),
        ("2020年2列目 vs 2010年の50a未満の全体", ins["sub50_2010"], ins["rest_2020"]),
    ]:
        sp = stats.spearmanr(a, b)
        rows.append({"比較": lab, "2010側合計": a.sum(), "2020側合計": b.sum(),
                     "比": b.sum() / a.sum() if a.sum() else np.nan,
                     "Spearman": sp.statistic})
    sp_den = stats.spearmanr(ins["den_2010"], ins["den_2020"])
    rows.append({"比較": "den_2020 (=2列の和) vs den_2010", "2010側合計": ins["den_2010"].sum(),
                 "2020側合計": ins["den_2020"].sum(),
                 "比": ins["den_2020"].sum() / ins["den_2010"].sum(),
                 "Spearman": sp_den.statistic})
    sp_dr = stats.spearmanr(ins["drain_2010"], ins["drain_2020"])
    rows.append({"比較": "排水良好（単位の整合確認）", "2010側合計": ins["drain_2010"].sum(),
                 "2020側合計": ins["drain_2020"].sum(),
                 "比": ins["drain_2020"].sum() / ins["drain_2010"].sum(),
                 "Spearman": sp_dr.statistic})
    t = pd.DataFrame(rows)
    print("\n=== 2020年の「田（30a程度以上～50a未満）」は何か（推定標本の市町村計のみで集計）===")
    print(t.to_string(index=False, float_format=lambda v: f"{v:,.4f}"))
    print("→ ラベルは 30-50a だが、対応するのは 2010年の **50a 未満の全体**である。")
    print("→ よって「30a以上シェア」の年間比較は総田面積シェアの比較になるので行わない。")
    print("→ 一方で 2列の和が den_2010 とほぼ同じ構成概念なので、**2020年の自前の分母**が作れる。")
    return t


def quartile_table(x, y, label, n_perm=N_PERM):
    """四分位遷移。タイが多いので (a) 同順位は乱数で割り、(b) 帰無は並べ替えで作る。

    `rank(method='first')` は同順位を行順で割ってしまい、ゼロが4割を占める
    本件では四分位がデータではなく行順で決まる（レビュー指摘2）。
    また「ランダムなら対角 25%」はタイのある分布では正しい帰無ではない。
    """
    n = len(x)
    if n < 8:
        return pd.DataFrame(), {}

    def q(v):
        jitter = RNG.random(len(v))
        return pd.qcut(pd.Series(v).rank(method="first") + jitter * 0,
                       4, labels=["Q1", "Q2", "Q3", "Q4"])

    def diag_far(xv, yv):
        qa = pd.qcut(stats.rankdata(xv, method="ordinal"), 4, labels=False)
        qb = pd.qcut(stats.rankdata(yv, method="ordinal"), 4, labels=False)
        d = (qa == qb).mean()
        f = (np.abs(qa - qb) >= 2).mean()
        return d, f, qa, qb

    # 同順位は毎回ランダムに割る（ゼロ同士の順序を行順で固定しない）
    xr = np.asarray(x, float) + RNG.random(n) * 1e-12
    yr = np.asarray(y, float) + RNG.random(n) * 1e-12
    diag, far, qa, qb = diag_far(xr, yr)
    tab = pd.crosstab(pd.Series(qa, name=f"{label} 2010"),
                      pd.Series(qb, name=f"{label} 2020"))
    tab.index = ["Q1", "Q2", "Q3", "Q4"][: len(tab.index)]
    tab.columns = ["Q1", "Q2", "Q3", "Q4"][: len(tab.columns)]

    # 帰無：2020側を並べ替える（タイ構造を保ったまま独立にする）
    nd = np.empty(n_perm)
    nf = np.empty(n_perm)
    for i in range(n_perm):
        d2, f2, _, _ = diag_far(xr, RNG.permutation(yr))
        nd[i], nf[i] = d2, f2
    stat = {"n": n, "対角": diag, "2四分位以上": far,
            "帰無の対角(並べ替え平均)": nd.mean(), "帰無の対角95%点": np.quantile(nd, 0.95),
            "帰無の2四分位以上(平均)": nf.mean()}
    print(f"\n=== 四分位の遷移（{label}、n={n}）===")
    print(tab.to_string())
    print(f"対角（四分位が変わらない）  : {diag:.1%}"
          f"   帰無（並べ替え）の平均 {nd.mean():.1%}（95%点 {np.quantile(nd, 0.95):.1%}）")
    print(f"2四分位以上動いた割合      : {far:.1%}"
          f"   帰無の平均 {nf.mean():.1%}")
    print("※ 帰無は『連続分布ならランダムで 25%』ではなく、**この標本のタイ構造を保った"
          "並べ替え**で作っている。ゼロが多いので前者は正しい帰無にならない。")
    return tab, stat


# %%
def main():
    a, b = load_2010(), load_2020()
    d = a.merge(b, on="city_id", how="inner")
    print(f"\n2010 ∩ 2020 = {len(d)} 市町村"
          f"（2010 のみ {len(a) - len(d)}、2020 のみ {len(b) - len(d)}）")

    # 推定標本に絞る。パネルが無いなら落とす（黙って全体を標本と呼ばない。指摘8）
    if not PANEL.exists():
        raise FileNotFoundError(
            f"パネル {PANEL} が無い。これが無いと『推定標本』の行が全マージと同じに"
            "なり、出力CSVが誤ったラベルで保存される。")
    ids = set(pd.read_csv(PANEL, usecols=["city_id"])["city_id"].unique())
    d["in_sample"] = d["city_id"].isin(ids)
    ins = d[d.in_sample].copy()
    lost = sorted(ids - set(d["city_id"]))
    print(f"パネルの市町村数 {len(ids)} のうち、両センサスに対応したのは {len(ins)}"
          f"（{len(ins) / len(ids):.1%}）。**マージできなかったのは {len(lost)} 市町村**")
    if lost:
        bypref = pd.Series([i // 1000 for i in lost]).value_counts().sort_index()
        pn = {8: "茨城", 9: "栃木", 10: "群馬", 11: "埼玉", 12: "千葉", 13: "東京", 14: "神奈川"}
        print("  都県別の欠落: "
              + "、".join(f"{pn.get(k, k)} {v}" for k, v in bypref.items()))
        print("  → 市町村合併でコードが変わった分。合併クロスウォークの構築は非Goal。"
              "**欠落は農村度について無作為ではない**ので、開示して限界に書く。")

    # 自前の分母の版（本命）と、分母を2010に固定した版（対照）
    ins["share50_2020"] = ins["n50_2020"] / ins["den_2020"].where(ins["den_2020"] > 0)
    ins["share50_2020_fix"] = ins["n50_2020"] / ins["den_2010"]

    diag_t = diagnose_2020_remainder(ins)

    # ---- 同一値ペアの検出（レビュー指摘1）----
    ins["same_n50"] = np.isclose(ins["n50_2010"], ins["n50_2020"], rtol=0, atol=1e-9)
    ins["both_zero"] = (ins["n50_2010"] == 0) & (ins["n50_2020"] == 0)
    n_same = int(ins["same_n50"].sum())
    n_bz = int(ins["both_zero"].sum())
    print(f"\n=== 同一値ペアの検出（独立な再測定かどうか）===")
    print(f"  50a以上面積が2010年と2020年で完全一致      : {n_same} / {len(ins)}"
          f"（{n_same / len(ins):.1%}）")
    print(f"    うち両年ゼロ                              : {n_bz}")
    print(f"    うち正値で一致（小数第2位まで）            : {n_same - n_bz}")
    pos = ins[ins["n50_2010"] > 0]
    print(f"  2010年が正値の {len(pos)} 市町村のうち一致    : "
          f"{int((ins['same_n50'] & (ins['n50_2010'] > 0)).sum())}"
          f"（{int((ins['same_n50'] & (ins['n50_2010'] > 0)).sum()) / len(pos):.1%}）")
    print("→ 10年離れた2回のセンサスで小数第2位まで一致するのは独立な再測定として考えにくい。")
    print("→ 再調査されなかった集落の『整備状況』項目の繰り越しと見られる。")
    print("→ **同一値ペアを含めた相関は独立な再測定の証拠にならないので、見出しは除外後を使う。**")

    # ---- 順位相関 ----
    nid = ins[~ins["same_n50"]]
    rows = []
    for samp_lab, sub in [("推定標本すべて", ins), ("**同一値ペアを除外**", nid)]:
        for name, xc, yc, use in [
            ("(B1) 50a以上シェア・各年の自前分母【本命】", "share50_2010", "share50_2020", "結論に使う"),
            ("(B2) 50a以上シェア・分母2010固定", "share50_2010", "share50_2020_fix", "対照"),
            ("(B') 50a以上の面積（水準）", "n50_2010", "n50_2020", "参考"),
        ]:
            if len(sub) < 3:
                continue
            x, y = sub[xc], sub[yc]
            sp, pe = stats.spearmanr(x, y), stats.pearsonr(x, y)
            rows.append({"標本": samp_lab, "n": len(sub), "比較対象": name, "扱い": use,
                         "Spearman": sp.statistic, "Spearman_p": sp.pvalue,
                         "Pearson": pe.statistic, "Pearson_p": pe.pvalue})
    s = pd.DataFrame(rows)
    print("\n=== 順位相関（T5 の本体。**見出しは「同一値ペアを除外」の (B1)**）===")
    with pd.option_context("display.width", 260, "display.max_columns", 20):
        print(s.to_string(index=False, float_format=lambda v: f"{v:.4f}"))

    # ---- 四分位遷移（同一値ペアを除外して、並べ替え帰無つき）----
    tab_all, st_all = quartile_table(ins["share50_2010"], ins["share50_2020"],
                                     "50a以上シェア・全体")
    tab_nid, st_nid = quartile_table(nid["share50_2010"], nid["share50_2020"],
                                     "50a以上シェア・同一値ペア除外")

    # ---- 検証の射程（レビュー指摘3）----
    print("\n=== 検証の射程：consol30 の分子のうち検証できる部分 ===")
    cov = ins["n50_2010"].sum() / ins["num_2010"].sum()
    covm = (ins["n50_2010"] / ins["num_2010"].where(ins["num_2010"] > 0)).median()
    n_pos_num = int((ins["num_2010"] > 0).sum())
    n_blind = int(((ins["num_2010"] > 0) & (ins["n50_2010"] == 0)).sum())
    n_zero_num = int((ins["num_2010"] == 0).sum())
    print(f"  面積加重：分子合計に対する 50a以上 の割合  : {cov:.1%}")
    print(f"  市町村別の同割合の中央値                    : {covm:.1%}")
    print(f"  残り（30-50a ほ区均平。**検証不能**）        : {1 - cov:.1%}")
    print(f"  **consol30 > 0 なのに 50a以上 がゼロの市町村**: {n_blind} / {n_pos_num}"
          f"（{n_blind / n_pos_num:.1%}）← この市町村群について検証は**情報ゼロ**")
    print(f"  consol30 = 0（分子ゼロ）の市町村            : {n_zero_num}")
    print("→ 集計シェアだけを引くと、この『情報ゼロの市町村群』が隠れる。限界に明記する。")

    ins["cov50"] = ins["n50_2010"] / ins["num_2010"].where(ins["num_2010"] > 0)
    big = nid[nid["city_id"].isin(ins.loc[ins["cov50"] >= 0.5, "city_id"])]
    if len(big) >= 10:
        sp = stats.spearmanr(big["share50_2010"], big["share50_2020"])
        print(f"\n  参考：50a以上が分子の50%以上を占め、かつ同一値でない {len(big)} 市町村では "
              f"Spearman = {sp.statistic:.4f}（p {sp.pvalue:.4f}）")

    # ---- 書き出し ----
    ins.sort_values("city_id").to_csv(OUT / "t5_consol30_compare.csv", index=False)
    s.to_csv(OUT / "t5_consol30_summary.csv", index=False)
    diag_t.to_csv(OUT / "t5_remainder_diagnosis.csv", index=False)
    qt = pd.concat({"全体": tab_all, "同一値ペア除外": tab_nid},
                   names=["標本"]) if not tab_nid.empty else tab_all
    qt.to_csv(OUT / "t5_consol30_quartile_transition.csv")
    pd.DataFrame([{"標本": "全体", **st_all}, {"標本": "同一値ペア除外", **st_nid}]).to_csv(
        OUT / "t5_consol30_quartile_stats.csv", index=False)
    print(f"\n書き出し: {OUT}/t5_consol30_compare.csv, t5_consol30_summary.csv, "
          f"t5_remainder_diagnosis.csv, t5_consol30_quartile_transition.csv, "
          f"t5_consol30_quartile_stats.csv")


if __name__ == "__main__":
    main()
