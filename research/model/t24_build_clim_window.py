"""T24 第0段. 気候平年アンカー窓の曝露 `clim_HD35` と、生育前半気温 `T_pre` を作る。

動機（`261127_causal_moderation_policy.md` §2）
----------------------------------------------
曝露窓には2つの属性がある。

  長さ      obs_n_days（都県別の定数 43-62日） … **決着済み**（S1 §1。c40 と相関 0.998）
  置き場所  heading_doy（**年ごとに気温で動く**） … **未検証**

`c40_HD35` は長さだけを固定しており、**置き場所は同じ年次アンカー出穂日のまま**
なので、置き場所の内生性には触っていない（相関 0.998 がその証拠）。

そこで窓を**市町村の平年出穂日**に固定した曝露を作る。

  W_i = [ round(mean_t heading_doy_it),  round(...) + obs_n_days_i )

これで W_i は市町村内で時間不変になり、`clim_HD35` は**固定暦窓内の実現気温
だけ**で動く。全国一律の固定暦月より良い（生物学的に正しい期間を市町村ごとに
保つ）。

**`c40` より良いのではなく、直す属性が違う**（2026年11月27日の code-review で訂正）。
`n_days` には `obs_n_days` をそのまま使うので、**窓長は都県別のまま**（43-62日）。

  c40   長さだけを固定（置き場所は年次アンカー出穂日のまま）
  clim  置き場所だけを固定（長さは都県別のまま）

**どちらも他方を直さない。** 実際この2つは汚染項を逆向きに動かす（doc §3.2）。

**平均を取る年数は市町村で違う**（市町村合併で短いパネルがある）。209市町村のうち
24年あるのは153件で、残り56件はそれより短い。したがって「24年平均」とは書けない。
しかも短いパネルは後期（2005-2006 開始）に偏り、出穂は温暖化で早まる（-3.6日/℃）
ので、該当市町村のアンカーは系統的に早い側に寄る。**窓は市町村内で時間不変なので
識別の主張は保たれる**が、年数の分布は下で必ず表示する。

あわせて第1段（π2）用の生育前半気温も作る。こちらも**時間不変の窓**で測る。

  W^pre_i = [ 都県の平均 transplant_doy,  市町村の平均 heading_doy )

**窓が年で動かないので、T_pre の年次変動は実現気温だけに由来する。**

入力
----
  research/model/kanto_panel_2000_2023.csv        heading_doy, obs_n_days, transplant_doy
  avg_temp_fixed/city_weighted_avg_temp_YYYY.csv  日次（city_id は "8201_水戸" 形式）

出力
----
  research/model/output/t24_clim_heat.csv
    city_id, year, clim_HD35, clim_HD34, clim_HD33, T_pre,
    clim_win_start, clim_win_end, pre_win_start, pre_win_end

実行は**リポジトリルート**から:
  python research/model/t24_build_clim_window.py
"""

# %%
from pathlib import Path

import numpy as np
import pandas as pd

PANEL = Path("research/model/kanto_panel_2000_2023.csv")
DAILY_DIR = Path("avg_temp_fixed")
OUT = Path("research/model/output")
YEARS = range(2000, 2024)
THRESHOLDS = {"clim_HD35": 35.0, "clim_HD34": 34.0, "clim_HD33": 33.0}


# %%
def city_windows():
    """市町村ごとの時間不変な窓（登熟期・生育前半）を作る。"""
    d = pd.read_csv(PANEL, encoding="utf-8-sig")
    need = ["city_id", "year", "prefecture", "heading_doy", "obs_n_days", "transplant_doy"]
    missing = [c for c in need if c not in d.columns]
    if missing:
        raise KeyError(f"パネルに必要な列が無い: {missing}")

    # 都県の平均移植日（transplant_doy は都県×年で一意なので、都県内で平均する）
    pre_start = (d.groupby("prefecture")["transplant_doy"].mean().round().astype(int)
                 .rename("pre_win_start"))

    g = d.dropna(subset=["heading_doy", "obs_n_days"]).groupby("city_id")
    w = pd.DataFrame({
        "prefecture": g["prefecture"].first(),
        "clim_win_start": g["heading_doy"].mean().round().astype(int),
        "n_days": g["obs_n_days"].first().astype(int),
        "n_years_heading": g["heading_doy"].size(),
        "sd_heading": g["heading_doy"].std(),
    }).reset_index()
    w["clim_win_end"] = w["clim_win_start"] + w["n_days"]
    w = w.merge(pre_start, left_on="prefecture", right_index=True, how="left")
    w["pre_win_end"] = w["clim_win_start"]        # 生育前半は平均出穂日まで

    bad = w[w["pre_win_start"] >= w["pre_win_end"]]
    if len(bad):
        raise ValueError(f"生育前半の窓が空の市町村がある:\n{bad}")

    print(f"市町村 {len(w)} 件の時間不変窓を作った。")
    print(f"  登熟期の開始 doy : 最小 {w.clim_win_start.min()}  中央 "
          f"{int(w.clim_win_start.median())}  最大 {w.clim_win_start.max()}")
    print(f"  窓長             : {sorted(w.n_days.unique())}")
    print(f"  出穂日の年次 sd  : 平均 {w.sd_heading.mean():.2f}日  最大 "
          f"{w.sd_heading.max():.2f}日  ← この分だけ本番の窓は年で動いている")
    print(f"  生育前半の窓     : 都県別の開始 doy = "
          f"{dict(pre_start.astype(int))}")

    # 「平年」が何年の平均なのか。市町村合併で短いパネルがある（指摘6）
    vc = w["n_years_heading"].value_counts().sort_index()
    print(f"  アンカーの年数   : 中央 {int(w.n_years_heading.median())}年  "
          f"最小 {int(w.n_years_heading.min())}年  "
          f"24年ある市町村 {int((w.n_years_heading == 24).sum())}/{len(w)}件")
    print(f"    年数の分布     : {dict(vc)}")
    if (w["n_years_heading"] < 24).any():
        se = w.sd_heading / np.sqrt(w.n_years_heading)
        n_short = int((w["n_years_heading"] < 24).sum())
        print(f"    【注意】24年未満が {n_short}件ある。アンカーの標準誤差は最大 "
              f"{se.max():.2f}日（{int(w.loc[se.idxmax(), 'n_years_heading'])}年の市町村）。")
        print("    短いパネルは後期に偏り、出穂は温暖化で早まるので、該当市町村の")
        print("    アンカーは系統的に早い側に寄る。窓は時間不変なので識別は保たれるが、")
        print("    『24年平均』とは書けない（doc §1.4）。")
    return w


def daily_year(y):
    """1年分の日次を読み、city_id を整数コードに直して doy を付ける。"""
    p = DAILY_DIR / f"city_weighted_avg_temp_{y}.csv"
    if not p.exists():
        raise FileNotFoundError(f"日次ファイルが無い: {p}")
    d = pd.read_csv(p, encoding="utf-8-sig", usecols=["time", "city_id", "TMP_mea", "TMP_max"])
    d["city_id"] = d["city_id"].astype(str).str.split("_").str[0].astype(int)
    t = pd.to_datetime(d["time"])
    d["doy"] = t.dt.dayofyear
    # うるう年で doy がずれるのを避け、非うるう年基準に揃える。
    # 2/29 は**落とす**（以前は doy 59 に潰していたので 2/28 と重複していた。指摘7）。
    if t.dt.is_leap_year.iloc[0]:
        d = d[~((t.dt.month == 2) & (t.dt.day == 29))].copy()
        d.loc[d["doy"] > 60, "doy"] -= 1
    out = d[["city_id", "doy", "TMP_mea", "TMP_max"]]
    assert not out.duplicated(["city_id", "doy"]).any(), f"{y}年に重複日がある"
    return out


# %%
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    w = city_windows()

    rows = []
    for y in YEARS:
        d = daily_year(y).merge(w[["city_id", "clim_win_start", "clim_win_end",
                                   "pre_win_start", "pre_win_end"]],
                                on="city_id", how="inner")
        rip = d[(d["doy"] >= d["clim_win_start"]) & (d["doy"] < d["clim_win_end"])]
        pre = d[(d["doy"] >= d["pre_win_start"]) & (d["doy"] < d["pre_win_end"])]

        agg = {}
        for name, thr in THRESHOLDS.items():
            agg[name] = rip.assign(hit=(rip["TMP_max"] >= thr).astype(float)) \
                           .groupby("city_id")["hit"].sum()
        agg["clim_n_obs"] = rip.groupby("city_id")["TMP_max"].size()
        agg["T_pre"] = pre.groupby("city_id")["TMP_mea"].mean()
        agg["pre_n_obs"] = pre.groupby("city_id")["TMP_mea"].size()
        a = pd.DataFrame(agg).reset_index()
        a["year"] = y
        rows.append(a)
        print(f"  {y}: 市町村 {len(a)}  clim_HD35 平均 {a['clim_HD35'].mean():.3f}"
              f"  T_pre 平均 {a['T_pre'].mean():.2f}℃")

    r = pd.concat(rows, ignore_index=True)
    r = r.merge(w[["city_id", "clim_win_start", "clim_win_end",
                   "pre_win_start", "pre_win_end", "n_days"]], on="city_id", how="left")

    # 窓の日数が揃っているかの検算（うるう年処理と年末跨ぎの確認）
    short = r[r["clim_n_obs"] != r["n_days"]]
    if len(short):
        print(f"\n【注意】登熟窓の日数が obs_n_days と一致しない行が {len(short)} 件ある。"
              f"窓が年末を跨いでいる可能性。該当市町村: "
              f"{sorted(short['city_id'].unique())[:10]}")
    else:
        print("\n登熟窓の日数はすべて obs_n_days と一致した。")

    # 生育前半の窓も同じように検算する（指摘8）
    r["pre_n_days"] = r["pre_win_end"] - r["pre_win_start"]
    bad_pre = r[r["pre_n_obs"] != r["pre_n_days"]]
    if len(bad_pre):
        print(f"【注意】生育前半窓の日数が合わない行が {len(bad_pre)} 件ある。該当市町村: "
              f"{sorted(bad_pre.city_id.unique())[:10]}")
    else:
        print("生育前半窓の日数もすべて窓幅と一致した。")

    out = OUT / "t24_clim_heat.csv"
    r.to_csv(out, index=False, encoding="utf-8-sig")
    print(f"\n書き出し: {out}  （{len(r)}行）")

    # 本番の obs_HD35 との相関（置き場所を固定した効果の大きさ）
    p = pd.read_csv(PANEL, encoding="utf-8-sig")[["city_id", "year", "obs_HD35", "c40_HD35"]]
    m = r.merge(p, on=["city_id", "year"], how="inner").dropna(subset=["obs_HD35"])
    print(f"\n=== 本番 obs_HD35 との比較（n={len(m)}）===")
    for c in ["clim_HD35", "c40_HD35"]:
        print(f"  {c:10s} Pearson {m[c].corr(m['obs_HD35']):.4f}"
              f"  Spearman {m[c].corr(m['obs_HD35'], method='spearman'):.4f}"
              f"  平均 {m[c].mean():.3f}（obs は {m['obs_HD35'].mean():.3f}）"
              f"  ゼロ率 {(m[c] == 0).mean():.1%}")
    print("→ clim は**置き場所だけ**を固定しており、窓長は都県別のまま。"
          "c40 は**長さだけ**を固定している。どちらも他方を直さないので、"
          "両者は比較可能な代替ではなく、**直す属性が違う2本**である（指摘5）。")
    print("→ 置き場所を固定しても曝露がほとんど変わらないなら、"
          "S1 §1.4 の機序（窓の変動は 35℃日が実質存在しない暦日に乗っている）が"
          "置き場所にも効いていることになる。")


if __name__ == "__main__":
    main()
