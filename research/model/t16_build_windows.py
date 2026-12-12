"""T16 第0段. 窓の感度表に要る2本の曝露を作る —— 固定暦月版と GDD のみ版。

実行はリポジトリルート(Yield_Climate/)から:
    python research/model/t16_build_windows.py

動機（`261004_goals_and_todo.md` T16、`261023_estimand_window_policy.md` §2.5）
------------------------------------------------------------------------------
曝露窓には属性が3つあり、既に2つは別タスクで切り分けてある。

  長さ      obs_n_days（都県別の定数 43-62日）        … S1（c20/c40/c50 で感応）
  置き場所  heading_doy が年ごとに動く                 … T24（clim_ で時間不変に）
  **アンカーの作り方**  GDD 推定 ＋ 都県×年の実測補正  … **本タスク**

現行の `obs_` は
    heading_doy = round(heading_gdd + offset),
    offset = 都県×年の実測出穂期 － GDD推定出穂日の都県平均
で作られている（`09phenology_anchored.py`）。GDD 閾値（base 10、都県別に校正）は
農学的な固定パラメータなので純粋に熱的だが、**実測出穂期アンカーは品種転換を
吸収しうる**（T7 の対象）。そこでアンカーを外した版を作る。

  gdd_   窓 = [heading_gdd, heading_gdd + obs_n_days)   実測補正なし
  obs_   窓 = [heading_doy, heading_doy + obs_n_days)   現行（= gdd_ ＋ offset）
  fix_   窓 = 7月1日 〜 8月31日（62日）                  全国一律の固定暦月

**3本は長さと置き場所の扱いが違うので、単独では「アンカーの効果」を分離しない。**
gdd_ と obs_ は**長さが同じで置き場所だけ offset ぶんずれる**ので、この2本の差が
アンカーの効果である。fix_ は長さも置き場所も違うので、**既存研究が使う窓との
距離**を測る対照にすぎない（分離した比較ではない）。

offset は平均 -0.48日・標準偏差 2.00日・最大 |7.0|日 なので、gdd_ と obs_ は
ほぼ同じ窓になる見込みである（`261023_estimand_window_policy.md` §2.5 の予想）。
**動かなければ「アンカーは精度のためで識別には効かない」と一行で済む。**

窓ごとのコントロールも作る（旧 T13）。`GSR_78`・`APCP_78` は7-8月固定暦月だが
heat は登熟期窓なので、本番スペックで固定暦月を使い続ける理由はない。

出力
----
  research/model/output/t16_windows.csv
      city_id, year, {gdd_,fix_}{HD35,HDD35,HDD35_tmax,GSR_rip,APCP_rip,n_days}
  research/model/output/t16_window_overlap.csv
      固定暦窓と登熟期窓の重なり（日数で測る。文書 §0.4 が引く値の出所）

検算
----
  同じ経路で obs_ を作り直し、コミット済みの `phenology_kanto_2000_2023.csv` と
  厳密に一致することを確かめる（一致しなければ窓の作り方を取り違えている）。
"""
# %%
import importlib.util
import os
from pathlib import Path

import numpy as np
import pandas as pd


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


ph = _load("ph", "Data_cleaning/06phenology_heat.py")
c8 = _load("c8", "Data_cleaning/08phenology_calibrated.py")
c9 = _load("c9", "Data_cleaning/09phenology_anchored.py")

CAL_PATH = Path("./results/crop_calendar_pref.csv")
PHENO = Path("./results/phenology_kanto_2000_2023.csv")
OUT = Path("./research/model/output/t16_windows.csv")
YEARS = range(2000, 2024)

# 感応表に載せる列。窓を変えても同じ列を測る。
KEEP = ["HD35", "HDD35", "HDD35_tmax", "GSR_rip", "APCP_rip", "n_days"]


def window_set(daily, heading, lengths, prefix):
    """都県別の長さで窓を切り、県ごとの集計を縦に積む（build_windows と同じ作法）。

    `build_windows` は `heading` を起点に集計を結合するので、**窓を作れなかった
    city-year も NaN で残る**。突合が成り立つように同じ構造にそろえる
    （起点を集計側にすると 7736 行が 7732 行になり、4行ぶん取りこぼす）。
    """
    out = []
    for pc, L in lengths.items():
        sub_head = heading[heading["pref_code"] == pc]
        if sub_head.empty:
            continue
        sub_daily = daily[daily["city_code"] // 1000 == pc]
        agg, _ = ph.window_aggregate(sub_daily, sub_head, 0, int(L) - 1, prefix)
        out.append(agg)
    agg = pd.concat(out, ignore_index=True)
    keys = heading[["city_id", "year"]].drop_duplicates()
    return keys.merge(agg, on=["city_id", "year"], how="left")


def fixed_month_window(daily, prefix):
    """7月1日〜8月31日（62日）の固定暦窓。

    `window_aggregate` をそのまま使えるように、出穂日を**その年の7月1日**に
    置き換えた擬似 heading を渡す。閏年でも7月1日の doy を年ごとに計算するので
    暦日として厳密に 7/1-8/31 になる。
    """
    keys = daily[["city_id", "year"]].drop_duplicates().copy()
    jul1 = {y: pd.Timestamp(year=int(y), month=7, day=1).dayofyear
            for y in keys["year"].unique()}
    keys["heading_doy"] = keys["year"].map(jul1).astype(float)
    # 7月(31日) + 8月(31日) = 62日 → offset 0..61
    agg, _ = ph.window_aggregate(daily, keys, 0, 61, prefix)
    return keys[["city_id", "year"]].merge(agg, on=["city_id", "year"],
                                           how="left")


# %%
if __name__ == "__main__":
    OUT.parent.mkdir(parents=True, exist_ok=True)

    daily = ph.load_daily(YEARS)
    cal_all = pd.read_csv(CAL_PATH)
    cal = cal_all[cal_all["year"].isin(YEARS)].copy()

    # 出穂日の推定は 09 と同一経路（ここを変えると比較が成り立たない）
    cal_tp = cal_all[cal_all["田植期"].notna()]
    transplant = c8.transplant_table(cal_tp, YEARS)
    thresholds = c8.calibrate_gdd(daily, cal_tp)
    heading = c8.estimate_heading_calibrated(daily, transplant, thresholds)
    heading = c9.anchor_heading(heading, cal)
    lengths = c9.ripening_length(cal_all)

    print("出穂日: heading_doy（現行）と heading_gdd（補正なし）の差")
    off = (heading["heading_doy"] - heading["heading_gdd"]).dropna()
    print("  平均 %+.3f 日、標準偏差 %.3f 日、最大 |%.1f| 日、ゼロの割合 %.1f%%"
          % (off.mean(), off.std(), off.abs().max(), 100.0 * (off == 0).mean()))

    pieces = []

    # --- 検算: 同じ経路で obs_ を作り直してコミット済み出力と突き合わせる ---
    print("\n検算: obs_ を作り直してコミット済みの phenology と突合")
    obs_new = window_set(daily, heading, lengths, "obs_")
    ref = pd.read_csv(PHENO)
    cols = ["obs_" + c for c in KEEP]
    m = obs_new[["city_id", "year"] + cols].merge(
        ref[["city_id", "year"] + cols], on=["city_id", "year"],
        how="inner", suffixes=("_new", "_ref"))
    assert len(m) == len(ref), "行数が違う: %d vs %d" % (len(m), len(ref))
    # 許容は列の性質で変える。日数（HD35・n_days）は整数なので**厳密一致**を
    # 要求する。合計・平均の列は CSV の往復と加算順序で最後の桁が動くので
    # 1e-9 まで許す（2.3e-13 が出ているのは APCP の合計）。
    EXACT = ("obs_HD35", "obs_n_days")
    for c in cols:
        a, b = m[c + "_new"].values, m[c + "_ref"].values
        assert (np.isfinite(a) == np.isfinite(b)).all(), c + ": 欠測パターンが違う"
        g = np.isfinite(a)
        d = float(np.nanmax(np.abs(a[g] - b[g]))) if g.any() else 0.0
        tol = 0.0 if c in EXACT else 1e-9
        print("  %-18s 最大差 %.3e  (許容 %.0e)%s"
              % (c, d, tol, "" if d <= tol else "  ← 超過"))
        assert d <= tol, "obs_ が再現しない: %s の最大差 %.3e" % (c, d)
    print("  → 一致（%d 行、日数は厳密 0）。窓の作り方は取り違えていない。" % len(m))

    # --- GDD のみ（実測アンカーを外す。長さは obs_ と同じ）---
    h_gdd = heading.copy()
    h_gdd["heading_doy"] = h_gdd["heading_gdd"]
    g = window_set(daily, h_gdd, lengths, "gdd_")
    pieces.append(g[["city_id", "year"] + ["gdd_" + c for c in KEEP]])

    # --- 固定暦月（7-8月）---
    f = fixed_month_window(daily, "fix_")
    pieces.append(f[["city_id", "year"] + ["fix_" + c for c in KEEP]])

    out = heading[["city_id", "year"]].drop_duplicates()
    for p in pieces:
        out = out.merge(p, on=["city_id", "year"], how="left")
    assert len(out) == len(ref), "行数が phenology と合わない"

    # --- 固定暦窓と登熟期窓はどれだけ重なるか ---
    # 「固定暦月は別の生育段階を測っている」という主張の根拠なので、
    # 印象で書かずに日数で測る。
    hv = heading.dropna(subset=["heading_doy"]).copy()
    ln = hv["pref_code"].map(lengths).astype(float)
    r_s = hv["heading_doy"].astype(float)
    r_e = r_s + ln - 1.0
    f_s = hv["year"].map(
        {y: pd.Timestamp(year=int(y), month=7, day=1).dayofyear
         for y in hv["year"].unique()}).astype(float)
    f_e = f_s + 61.0
    # 7月31日の DOY は年で違う（閏年は 213、平年は 212）。7月1日を年ごとに
    # 求めているのに、ここだけ 212 を直書きしては暦の扱いが不整合になる。
    jul31 = hv["year"].map(
        {y: pd.Timestamp(year=int(y), month=7, day=31).dayofyear
         for y in hv["year"].unique()}).astype(float)
    ov = np.maximum(0.0, np.minimum(f_e, r_e) - np.maximum(f_s, r_s) + 1.0)
    rl = r_e - r_s + 1.0
    lap = pd.DataFrame([{
        "ripening_len": rl.mean(),
        "overlap_days": ov.mean(),
        "overlap_pct_of_ripening": 100.0 * ov.mean() / rl.mean(),
        "fixed_days_outside_ripening": 62.0 - ov.mean(),
        "fixed_pct_outside": 100.0 * (62.0 - ov.mean()) / 62.0,
        "ripening_days_missed": (rl - ov).mean(),
        "pct_heading_by_jul31": 100.0 * (r_s <= jul31).mean(),
        "pct_ripening_ends_after_aug31": 100.0 * (r_e > f_e).mean(),
        "heading_doy_mean": r_s.mean(),
        "heading_doy_median": r_s.median(),
    }])
    print("\n固定暦窓(7/1-8/31, 62日)と登熟期窓の重なり")
    print("  出穂日 平均 DOY %.1f / 中位 DOY %.0f（8月上旬）"
          % (r_s.mean(), r_s.median()))
    print("  登熟期窓の長さ 平均 %.2f 日、重なり 平均 %.2f 日"
          "（登熟期窓の %.1f%%）"
          % (rl.mean(), ov.mean(), 100.0 * ov.mean() / rl.mean()))
    print("  固定暦窓 62日のうち登熟期でない日 平均 %.2f 日（%.1f%%）"
          % (62.0 - ov.mean(), 100.0 * (62.0 - ov.mean()) / 62.0))
    print("  登熟期窓のうち固定暦窓が捉えない日 平均 %.2f 日"
          "（登熟期窓が8/31より後に終わるのが %.1f%%）"
          % ((rl - ov).mean(), 100.0 * (r_e > f_e).mean()))
    print("  出穂が7/31以前の city-year は %.1f%%"
          % (100.0 * (r_s <= jul31).mean()))
    lap.to_csv("research/model/output/t16_window_overlap.csv",
               index=False, encoding="utf-8-sig")

    print("\n窓ごとの HD35 の要約（全 city-year）")
    ref_obs = ref[["city_id", "year", "obs_HD35", "obs_n_days"]]
    chk = out.merge(ref_obs, on=["city_id", "year"], how="left")
    for tag in ("fix_", "gdd_", "obs_"):
        hd, nd = tag + "HD35", tag + "n_days"
        print("  %-5s HD35 平均 %6.3f 日 (sd %5.3f)、窓長 平均 %5.2f 日、"
              "ゼロの割合 %5.1f%%"
              % (tag, chk[hd].mean(), chk[hd].std(), chk[nd].mean(),
                 100.0 * (chk[hd] == 0).mean()))
    print("  gdd_ と obs_ の HD35 の相関 = %.6f、最大差 %.1f 日、"
          "完全一致の割合 %.1f%%"
          % (chk["gdd_HD35"].corr(chk["obs_HD35"]),
             (chk["gdd_HD35"] - chk["obs_HD35"]).abs().max(),
             100.0 * (chk["gdd_HD35"] == chk["obs_HD35"]).mean()))
    print("  fix_ と obs_ の HD35 の相関 = %.6f"
          % chk["fix_HD35"].corr(chk["obs_HD35"]))

    # パネル側の `city_id` は**整数の市町村コード**（8201）で、phenology の
    # `city_id` は "8201_水戸" 形式である。R で結合するので整数に直す
    # （`09phenology_anchored.py` が `city_code` を作るのと同じ処理）。
    out["city_id"] = out["city_id"].str.split("_", n=1).str[0].astype(int)
    assert out["city_id"].notna().all()
    assert not out.duplicated(["city_id", "year"]).any(), "鍵が重複している"

    out.to_csv(OUT, index=False, encoding="utf-8-sig")
    print("\n書き出し完了: %s  %s（city_id は整数の市町村コード）"
          % (OUT, out.shape))
