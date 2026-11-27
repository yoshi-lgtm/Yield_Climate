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
2020年センサスの農業集落カードは田の区画規模別面積を 2 区分（50a以上、
30a程度以上～50a未満）しか持たず、**0.2～0.3ha 帯が無いので分母 den が
立たない**。したがって 2020年の `consol30` を同じ定義で再構築することは
できない。水準は非可比だが、必要なのは順位の安定性なので問題ない。

区切りの対応（2010 → 2020）と、like-with-like にするための処理
--------------------------------------------------------------
  2010: 田（1ha以上）＋田（0．5～1．0ha）          ≡ 50a 以上（条件なし）
        田（0．3～0．5haほ区均平）                   ≡ 30–50a の**ほ区均平のみ**
        田（0．3～0．5haその他）                     ≡ 30–50a の**その他**
  2020: 田（50a以上）                               ≡ 50a 以上（条件なし）
        田（30a程度以上～50a未満）                   ≡ 30–50a（**ほ区均平の内訳なし**）

**区画規模の境界（50a・30a）は一致しているが、「ほ区均平」の次元が
2020年版には無い。** 本稿の `consol30` は 30–50a 帯に「ほ区均平」条件を
課した定義（＝区画規模と均平を同時に見ている）なので、2020年版と
そのまま比べると**時間の違いではなく定義の違いを測ってしまう**。

実際、茨城の合計で 2010年の「30–50a ほ区均平」は 162,145 に対し、2020年の
「30–50a」は 290,703 である（単位は同じ。`排水良好` の合計が 482,173 対
483,320 でほぼ一致することで確認した）。差は「その他」が入るかどうかである。

そこで**区画規模だけで揃えた2つの指標で順位を比べる**。

  (B) 50a以上シェア  ← **最も厳密な like-with-like。両年とも条件なしの純粋な規模区分**
        2010: (田1ha以上 ＋ 田0.5–1.0ha) / den_2010
        2020: 田（50a以上） / den_2010
  (A) 30a以上シェア（規模のみ。ほ区均平条件を 2010 側でも外す）
        2010: (50a以上 ＋ 30–50aほ区均平 ＋ 30–50aその他) / den_2010
        2020: (田50a以上 ＋ 田30a程度以上～50a未満) / den_2010

いずれも分母は 2010年の den（0.2ha以上の田面積）に固定する。分母の時点が
古いので水準は田の減少分だけ上振れするが、**順位の比較には使える**。

**検証できないこと（限界として記録する）**：2020年センサスは「ほ区均平」の
内訳を落としたので、**本稿の `consol30` の定義そのものの時間不変性は
検証できない**。確かめられるのは区画規模の次元だけである。

出力
----
  research/model/output/t5_consol30_compare.csv   市町村別の 2010/2020 対応
  research/model/output/t5_consol30_summary.csv   相関と遷移行列の要約

実行は**リポジトリルート**から:
  python research/model/t5_consol30_time_invariance.py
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

# 2010年センサス（GA0001_2014_2010_*.xlsx、列名は大文字）
SIZE_COLS_2010 = [
    "田（1ha以上）",
    "田（0．5～1．0ha）",
    "田（0．3～0．5haほ区均平）",
    "田（0．3～0．5haその他）",
    "田（0．2～0．3haほ区均平）",
    "田（0．2～0．3haその他）",
]
# 本稿の consol30 の分子（10build_panel.py と同一）。30-50a 帯に「ほ区均平」条件が付く。
NUM_2010 = SIZE_COLS_2010[:3]
# like-with-like 用。規模だけで揃える。
N50_2010 = SIZE_COLS_2010[:2]          # (B) 50a 以上
N30_2010 = SIZE_COLS_2010[:4]          # (A) 30a 以上（ほ区均平条件を外す）

# 2020年センサス（列名は小文字）
N50_2020 = ["田（50a以上）"]                                   # (B)
N30_2020 = ["田（50a以上）", "田（30a程度以上～50a未満）"]      # (A)


# %%
def _muni_totals(d, pref_c, city_c, kcity_c, rcom_c):
    """市町村計の行だけ残す。KCITY=='00' & RCOM=='000'、CITY=='000' は都県計なので除く。"""
    for c, w in [(pref_c, 2), (city_c, 3), (kcity_c, 2), (rcom_c, 3)]:
        d[c] = d[c].astype(str).str.zfill(w)
    m = d[(d[kcity_c] == "00") & (d[rcom_c] == "000") & (d[city_c] != "000")].copy()
    m["city_id"] = (m[pref_c] + m[city_c]).astype(int)
    return m


def load_2010():
    frames = [pd.read_excel(p) for p in sorted(CONSOL_DIR.glob("GA0001_2014_2010_*.xlsx"))]
    if not frames:
        raise FileNotFoundError("Consolidation_data/GA0001_2014_2010_*.xlsx が見つからない")
    m = _muni_totals(pd.concat(frames, ignore_index=True), "PREF", "CITY", "KCITY", "RCOM")
    for c in SIZE_COLS_2010:
        m[c] = pd.to_numeric(m[c], errors="coerce").fillna(0)
    m["den_2010"] = m[SIZE_COLS_2010].sum(axis=1)       # 0.2ha 以上の田面積
    m["num_2010"] = m[NUM_2010].sum(axis=1)             # 本稿の分子（ほ区均平条件つき）
    m["n50_2010"] = m[N50_2010].sum(axis=1)             # (B) 50a 以上
    m["n30_2010"] = m[N30_2010].sum(axis=1)             # (A) 30a 以上（規模のみ）
    m = m[m["den_2010"] > 0].copy()
    m["consol30"] = m["num_2010"] / m["den_2010"]
    m["share50_2010"] = m["n50_2010"] / m["den_2010"]
    m["share30_2010"] = m["n30_2010"] / m["den_2010"]
    cols = ["city_id", "den_2010", "num_2010", "consol30",
            "n50_2010", "share50_2010", "n30_2010", "share30_2010"]
    out = m[cols].drop_duplicates("city_id")
    print(f"2010年センサス: {len(out)} 市町村（den > 0）")
    return out


def load_2020():
    """2020年センサス。千葉は GA0001_2015_2020_12.xlsx（列レイアウトは他県と一致）。"""
    paths = sorted(CONSOL_DIR.glob("GA0001_2020_2020_*.xlsx"))
    chiba = CONSOL_DIR / "GA0001_2015_2020_12.xlsx"
    if chiba.exists():
        paths.append(chiba)
    frames = [pd.read_excel(p) for p in paths]
    if not frames:
        raise FileNotFoundError("2020年センサスのファイルが見つからない")
    d = pd.concat(frames, ignore_index=True)
    missing = [c for c in N30_2020 if c not in d.columns]
    if missing:
        raise KeyError(f"2020年センサスに想定列が無い: {missing}")
    m = _muni_totals(d, "pref", "city", "kcity", "rcom")
    for c in N30_2020:
        m[c] = pd.to_numeric(m[c], errors="coerce").fillna(0)
    m["n50_2020"] = m[N50_2020].sum(axis=1)
    m["n30_2020"] = m[N30_2020].sum(axis=1)
    out = m[["city_id", "n50_2020", "n30_2020"]].drop_duplicates("city_id")
    print(f"2020年センサス: {len(out)} 市町村（{len(paths)} ファイル）")
    return out


# %%
def main():
    a, b = load_2010(), load_2020()
    d = a.merge(b, on="city_id", how="inner")
    print(f"\n2010 ∩ 2020 = {len(d)} 市町村"
          f"（2010 のみ {len(a) - len(d)}、2020 のみ {len(b) - len(d)}）")
    print("※ 市町村合併でコードが変わった分は落ちる。合併クロスウォークの構築は非Goal なので、"
          "マージできた市町村だけで順位を比べる。")

    # 推定標本（パネルに現れる市町村）に絞る
    if PANEL.exists():
        ids = set(pd.read_csv(PANEL, usecols=["city_id"])["city_id"].unique())
        d["in_sample"] = d["city_id"].isin(ids)
        print(f"うち推定標本に含まれるのは {int(d['in_sample'].sum())} 市町村")
    else:
        d["in_sample"] = True
        print(f"※ パネル {PANEL} が無いので標本の絞り込みをしない")

    # 分母は 2010 の den に固定する。水準は分母の時点ずれで上振れするが順位には使える。
    d["share50_2020"] = d["n50_2020"] / d["den_2010"]
    d["share30_2020"] = d["n30_2020"] / d["den_2010"]
    # 参考：本稿の consol30（ほ区均平条件つき）と 2020 の規模のみ指標。**定義が違うので
    # 時間の違いではなく定義の違いを測る。** 対照として出すだけで、結論には使わない。
    d["consol30_vs_share30_2020"] = d["share30_2020"]

    rows = []
    for label, sub in [("全マージ市町村", d), ("推定標本のみ", d[d.in_sample])]:
        n = len(sub)
        if n < 3:
            continue
        for name, x, y, use in [
            ("(B) 50a以上シェア【本命・最も厳密】", sub["share50_2010"], sub["share50_2020"], "結論に使う"),
            ("(A) 30a以上シェア（規模のみ）", sub["share30_2010"], sub["share30_2020"], "結論に使う"),
            ("(B') 50a以上の面積（水準）", sub["n50_2010"], sub["n50_2020"], "参考"),
            ("(X) consol30 vs 2020の30a規模のみ", sub["consol30"], sub["share30_2020"], "×定義違い。使わない"),
        ]:
            sp = stats.spearmanr(x, y)
            pe = stats.pearsonr(x, y)
            rows.append({
                "標本": label, "n": n, "比較対象": name, "扱い": use,
                "Spearman": sp.statistic, "Spearman_p": sp.pvalue,
                "Pearson": pe.statistic, "Pearson_p": pe.pvalue,
            })

    s = pd.DataFrame(rows)
    print("\n=== 順位相関（T5 の本体） ===")
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print(s.to_string(index=False, float_format=lambda v: f"{v:.4f}"))

    # 四分位の遷移（推定標本。(B) の定義で）
    ins = d[d.in_sample].copy()
    tab = pd.DataFrame()
    if len(ins) >= 8:
        ins["q2010"] = pd.qcut(ins["share50_2010"].rank(method="first"), 4,
                               labels=["Q1", "Q2", "Q3", "Q4"])
        ins["q2020"] = pd.qcut(ins["share50_2020"].rank(method="first"), 4,
                               labels=["Q1", "Q2", "Q3", "Q4"])
        tab = pd.crosstab(ins["q2010"], ins["q2020"])
        diag = np.trace(tab.values) / tab.values.sum()
        off2 = (np.abs(np.subtract.outer(np.arange(4), np.arange(4))) >= 2)
        far = tab.values[off2].sum() / tab.values.sum()
        print(f"\n=== 四分位の遷移（(B) 50a以上シェア。推定標本 n={len(ins)}）===")
        print(tab.to_string())
        print(f"対角（四分位が変わらない）: {diag:.1%}  ランダムなら 25%")
        print(f"2四分位以上動いた割合      : {far:.1%}  ランダムなら 37.5%")

        print("\n=== 水準の動き（推定標本）===")
        for c, lab in [("consol30", "consol30 2010（本稿の定義）"),
                       ("share50_2010", "50a以上シェア 2010"),
                       ("share50_2020", "50a以上シェア 2020（分母2010固定）"),
                       ("share30_2010", "30a以上シェア 2010（規模のみ）"),
                       ("share30_2020", "30a以上シェア 2020（分母2010固定）")]:
            v = ins[c]
            print(f"  {lab:38s} 平均 {v.mean():.4f}  中央値 {v.median():.4f}  sd {v.std():.4f}")
        print("※ 2020 の水準は分母が 2010 のままなので、田の減少分だけ上振れする。"
              "水準差を整備の進捗と読んではいけない。")
        print("※ 2020年センサスは「ほ区均平」の内訳を落としたので、**本稿の consol30 の"
              "定義そのものの時間不変性は検証できない**。確かめられるのは区画規模の次元だけ。")

        # ---- 検証できた部分は consol30 の分子の何割か（これが T5 の強さを決める）----
        print("\n=== 検証の射程：consol30 の分子の内訳（推定標本）===")
        cov = ins["n50_2010"].sum() / ins["num_2010"].sum()
        covm = (ins["n50_2010"] / ins["num_2010"].where(ins["num_2010"] > 0)).median()
        print(f"  分子合計に対する 50a以上 の割合        : {cov:.1%}")
        print(f"  市町村別の同割合の中央値                : {covm:.1%}")
        print(f"  残り（30-50a ほ区均平。**検証不能**）    : {1 - cov:.1%}")
        print("  → (B) が安定でも、それは consol30 の分子の一部しか保証しない。"
              "T5 は「時間不変が確認された」ではなく「確認できたのはこの範囲」と書く。")
        ins["cov50"] = ins["n50_2010"] / ins["num_2010"].where(ins["num_2010"] > 0)

        # 50a以上が分子の過半を占める市町村に限った順位相関（射程が広い部分標本）
        big = ins[ins["cov50"] >= 0.5]
        if len(big) >= 10:
            sp = stats.spearmanr(big["share50_2010"], big["share50_2020"])
            print(f"\n  参考：50a以上が分子の50%以上を占める {len(big)} 市町村に限ると "
                  f"Spearman = {sp.statistic:.4f} (p {sp.pvalue:.4f})")

    d.sort_values("city_id").to_csv(OUT / "t5_consol30_compare.csv", index=False)
    s.to_csv(OUT / "t5_consol30_summary.csv", index=False)
    if not tab.empty:
        tab.to_csv(OUT / "t5_consol30_quartile_transition.csv")
    print(f"\n書き出し: {OUT}/t5_consol30_compare.csv, t5_consol30_summary.csv"
          + (", t5_consol30_quartile_transition.csv" if not tab.empty else ""))


if __name__ == "__main__":
    main()
