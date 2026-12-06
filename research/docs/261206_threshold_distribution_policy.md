# 閾値回帰と分布共変量の方針（中間報告 FB への応答）

**作成日：2026年12月6日**
**位置づけ：文献の原典確認と設計判断。推定は走らせていない。**

中間報告で2つの FB を受けた。

1. **気温の効き方は離散的ではないか**（かなり暑い2010・2023 と涼しい2015 以外は効果が出ていない）→ Hansen (1999) の閾値回帰で閾値を推定する。推論は工夫が必要
2. **気温の分布を右辺に入れてしまえるのではないか** → scalar-on-distribution regression

両方の原典を確認した。本書はその記録と、**卒論に入れるもの・修論に送るもの・入れないもの**の切り分けである。

---

## 0. 要点

### 0.1 FB の前提は、本稿が既に答えを出している。そして答えの方が強い

「2010・2023・2015 以外は効かない」は**年についての離散性**の観察だが、T22 §4.2 の結論は

> $\hat\delta_t$ の24本は24個の自由パラメータではなく「**一本の用量曲線を24通りの曝露分布で評価したもの**」

である。2010年が効くのは平均 HD35 9.67日が $h^{*}$ = 5.62日を超えているから、2015年が −27.2% を引くのは 6–10日のセルに乗っているからで、**年についての離散性は用量依存の射影**である。

→ **したがって閾値回帰は年方向ではなく用量方向に当てる。** 年方向に regime を切ると (i) §3.1 の交換可能性の診断（SE の最大/最小 15.6倍・温暖化トレンド）に戻るだけで、(ii) T27 が示した通り年 × 非線形基底はランク落ちする（179列 rank 157）。

**中間報告への応答としては、FB をそのまま受けるより、この区別を立てて返す方が強い。**

### 0.2 Hansen (1999) は使えるが、原典の定理をそのまま使うことはできない

原典が自分で3つに切り分けている（§4.1・§4.3・§5）。**その切り分けに従うと本稿で何が出せるかが決まる。**

| 対象 | 可否 | 根拠（原典） |
|---|---|---|
| **閾値効果の有無の検定**（$F$ ＋ 個体ブロック・ブートストラップ） | **できる。整数 `obs_HD35` でも障害が小さい** | 帰無の下では閾値が存在しないので Assumption 7（$q$ の連続性）が効かない |
| **$\hat\gamma$ の点推定**（グリッドは $q$ の相異値） | **できる** | §3.2：$S(\gamma)$ は $q_{it}$ の相異値でしか動かない階段関数 |
| **$\gamma$ の LR 信頼区間**（Theorem 1） | **出せない** | Assumption 7（$q$ は連続分布で閾値に正の密度）・Assumption 8（$q_{it}=\gamma$ を排除）に整数 `obs_HD35` が抵触。加えてクラスターでは臨界値が別（§5） |
| **regime 別スロープの区間** | **できる（クラスター頑健）** | §4.3 が White を勧めている箇所の自然な拡張 |

### 0.3 不均衡パネルが一番重い制約で、費用は計算した

原典 脚注1：**"It is unknown if the results extend to unbalanced panels."**
原典 §5.1：**"Our methods are designed for balanced panels, so we took the subset of 565 firms which are observed for the years 1973–1987."**

**Hansen 自身が不均衡データから均衡部分標本を取っている。** 本稿のパネルで数えた（`research/model/kanto_panel_2000_2023.csv`）。

| | |
|---|---|
| 全体 | **209市町村・4,588行**（分析標本 4,584 との差4は欠測落ち） |
| **24年そろう市町村** | **155（3,720行 ＝ 81.1%、市町村の 74.2%）** |
| **HD35 ≥ 11 の観測の保持率** | **350 → 326 ＝ 93.1%** |
| 落ちる内訳 | 19年 23市町村・18年 12市町村（**平成の大合併の出入り**）＋ 22年1・15年1・13年2・12年1・11年1 |

→ **費用は行の19%だが、重みの97%が乗る高曝露部分は93%残る。** 均衡核に落として原典の前提を守る道は開いている。**落ちる市町村が平成の大合併と相関する**点は T6 §1.5 と同じ留保を付ける。

### 0.4 scalar-on-distribution はペナルティを使わない。恒等式は生き残る

**これが一番重要な発見である。** Trinh et al. §3 は明示的に

> we use the **low dimensional regression approach which keeps the dimensionality of the basis small relative to the sample size and thus does not require penalization**

> after transformation of the compositional covariates by any transformation in the log-ratio family (isometric or additive log-ratio), the estimation of such a model **can be done by ordinary least squares**

ilr 変換は**決定的な固定線形写像**で、その後は普通の OLS。したがって **FWL が効き、$\tilde D$ は本物の射影残差のままで、$b$ は「その群の係数」であり続ける ＝ §3.1 の4項恒等式がそのまま成立する。**

→ **§10 の「ペナルティ付き平滑化を使わない」は分布共変量を排除しない。** 禁止の対象はペナルティであって、分布を右辺に入れること自体ではない。**§10 にこの射程の限定を書く。**

（ペナルティが出てくるのは**密度版の共変量を作る前処理**だけ —— ヒストグラムを滑らかな密度に直す段。組成版（ヒストグラムをそのまま組成ベクトルとして使う）なら前処理もない。）

### 0.5 Trinh et al. は「ヒント」ではなく直接の先行研究で、シナリオの構造が T23 と同型

**水稲・ベトナム63省30年・日最高/最低気温・1℃等幅ビン**で、**Schlenker & Roberts (2009) を出発点として明示的に批判**している（$\mathbb{R}^D$ の加法はビン頻度ベクトルを返さないので、ビン頻度は単体上の組成データとして扱うべき）。そして

> we also incorporate two discrete densities as compositional covariates ... after testing the inclusion of **interactions between the two discrete densities and the five regional dummies**

**密度 × 地域ダミーの交差項を入れている。これは本稿の $h\times c$ の密度版である。**

シナリオ影響は

$$\hat Y^{s_1}_i-\hat Y^{s_0}_i=\big\langle \mathrm{clr}\,\hat\beta_r(t),\ \mathrm{clr}\,\Delta_i(t)\big\rangle_{L^2_0}$$

で、**係数の固定ウェイト線形汎関数**である（方向曲線 $\Delta_i$ が重みの役）。SE は閉形式（Appendix）。→ **T21・T23 の「同一 VCV から直接出る、delta method も bootstrap も不要」という性質がそのまま移る。** $Q$ の選び方を研究者が決める問題が、方向曲線の選び方に置き換わるだけである。

### 0.6 ただし Trinh et al. の識別は本稿より明確に弱い。そこが修論の空き地である

- **省FEなし・年FEなし**（地域ダミー5本 ＋ 線形トレンドのみ）。本稿は市町村FE ＋ 年FE
- **誤差は i.i.d. ガウス**。63省×30年の空間パネルで**クラスターなし**
- 密度 × 地域の交差項を**検定してから選んでいる** ＝ **post-selection**。本稿が §5.3.1 で自分から開示・撤回したのと同じ自由度

→ **「正しい共変量オブジェクト（密度）× 信用できるパネル設計（単位FE ＋ 年FE ＋ クラスター頑健）」の組み合わせが、この文献にまだない。** そして本稿は、その組み合わせで密度交差項が何を識別するかを問う道具（恒等式・重み分解・A3 の値段）を既に持っている。

---

## 1. 書誌（原典で確認した。2026年12月6日）

### 1.1 Hansen (1999)

> **Hansen, B. E. (1999). "Threshold effects in non-dynamic panels: Estimation, testing, and inference." *Journal of Econometrics*, 93, 345–368.**

- PII S0304-4076(99)00025-1。JEL C33; C12; C13。Received 1 June 1997; revised 1 March 1999; accepted 1 April 1999
- 手元のファイルは `reading_list/Hansen(1999).pdf`
- **号（issue）が著者版 PDF に記載されていない。** Cinelli & Hazlett と同じ扱いにする —— **巻と頁だけで引き、号は書かない**（§10）
- 原典が参照する関連：Hansen (1996)（ブートストラップで Davies 問題を扱う）、Chan (1993)、Chan & Tsay (1998)、Davies (1977, 1987)、Andrews & Ploberger (1994)。**いずれも本稿では引かない見込みだが、引くなら原典に当たる**

### 1.2 Trinh Thi, Thomas-Agnan & Simioni

> **Trinh Thi, H., Thomas-Agnan, C., & Simioni, M. (2025). "Scalar-on-distribution regression for assessing the impact of climate change on rice yield in Vietnam." TSE Working Paper n. 1410, December 2025.**

- 手元のファイルは `reading_list/Trinh_Thomas-Agnan_Simioni_2023.pdf`。**ファイル名の 2023 は誤り（2025年12月）。** Mimura/Miura と同じ型の誤りなので、**ファイル名を根拠にしない**
- **著者名の表記が文書内で揺れている**：表紙は "Thi-Huong Trinh"、本文著者欄は "Huong Trinh Thi"。ベトナム語の姓は Trinh。"These authors contributed equally to this work."
- 所属：Thuongmai University（Hanoi）／Toulouse School of Economics, University of Toulouse Capitole／MoISA, University of Montpellier（INRAE）
- **ワーキングペーパーなので、引用時に公刊版の有無を再確認する**（Springer 系の書式なので投稿中と見える）
- 原典が依拠する方法文献（本稿が引く見込みのあるもの）：
  - Schlenker, W., & Roberts, M. J. (2009). PNAS **106**(37), 15594–15598 ← 既に `reading_list/` にある
  - Carter, C., Cui, X., Ghanem, D., & Mérel, P. (2018). *Annual Review of Resource Economics* **10**(1), 361–380（気候計量のレビュー）
  - Talská, R., Hron, K., & Grygar, T. M. (2021). *Mathematical Geosciences* **53**(7), 1667–1695（**低次元・非ペナルティの根拠**）
  - Machalová, J., Talská, R., Hron, K., & Gába, A. (2021). *Computational Statistics* **36**(2), 1031–1064（compositional splines）
  - van den Boogaart, K. G., Egozcue, J. J., & Pawlowsky-Glahn (2014). *ANZJS* **56**(2), 171–194（Bayes Hilbert spaces）
  - **いずれも Trinh et al. の参照リストから取った二次情報である。引くなら原典に当たる**

---

## 2. Hansen (1999) の内容（確認した範囲）

### 2.1 モデルと推定

$$y_{it}=\mu_i+\beta_1'x_{it}\,I(q_{it}\le\gamma)+\beta_2'x_{it}\,I(q_{it}>\gamma)+e_{it}$$

- 個体FE 変換（within）の後、**$\gamma$ について集中化した残差平方和 $S(\gamma)$ を最小化**する
- $S(\gamma)$ は $q_{it}$ の相異値でしか動かない**階段関数**（高々 $nT$ 段）なので、**グリッド探索は相異値の上だけでよい**（§3.2）
- **トリミングが必要**：「どちらの regime にも最低限の割合（1% とか 5%）の観測が入るように探索範囲を制限する」（§3.1）

### 2.2 検定（Davies 問題）

帰無 $H_0:\beta_1=\beta_2$ の下で $\gamma$ が識別されないので、$F=(S_0-S(\hat\gamma))/\hat\sigma^2$ は**非標準分布**を持つ（Davies 問題）。原典は Hansen (1996) のブートストラップを勧める。

**その手続きが、私が当初誤解していた点である。**

> Take the regression residuals, and **group them by individual**: $\hat e_i^*=(\hat e^*_{i1},\hat e^*_{i2},\dots,\hat e^*_{iT})$. Treat the sample $\{\hat e^*_1,\dots,\hat e^*_n\}$ as the empirical distribution to be used for bootstrapping. Draw (with replacement) a sample of size $n$ from the empirical distribution ...

**個体ごとに残差ベクトルを丸ごと再抽出するので、個体内の任意の系列相関は最初から許されている。** Hansen の個体 $i$ ＝本稿の市町村なので、**クラスター構造は原典のまま一致する。** 回帰子 $x_{it}$ と閾値変数 $q_{it}$ は固定したまま、$y$ を帰無の下で生成し直す。応用では 300 回。

**それでもワイルド・クラスターに替える理由は残るが、別の理由である**：

1. **不均衡だと残差ベクトルの長さが違って貼り替えられない**（→ 均衡核を使うなら解消する）
2. **クラスター間の分散不均一**はベクトル貼り替えでは扱えない（市町村規模がばらばら、$G$ = 209）

### 2.3 $\gamma$ の信頼区間と、その前提

$LR(\gamma)=(S(\gamma)-S(\hat\gamma))/\hat\sigma^2$ の「no-rejection region」で作る。Theorem 1：$LR(\gamma)\Rightarrow\xi$、$P(\xi\le x)=(1-\exp(-x/2))^2$。

**前提（Appendix の Assumptions）が本稿のデータに抵触する。**

- **Assumption 7**："excludes continuous threshold models (see Chan and Tsay, 1998), and requires [that the] threshold variable $q_{it}$ [be] **continuously distributed with positive support at the threshold**"
- **Assumption 8**："excludes the possibility that $q_{it}=\gamma$ for $t=1,2,\dots,T$"
- **Assumption 5**：$\delta_n=n^{-\alpha}c\to 0$（閾値効果を「小さく」する再正規化で、$\hat\gamma$ の収束を遅くする）。原典自身が「不自然とまでは言えないが、$\delta$ が小さい場合の方が近似が良いことを示唆する」と書いている

`obs_HD35` は**非負整数・ゼロ率 37.1%・中央値1日**なので、Assumption 7 と 8 の両方に抵触する。**$\gamma$ は整数の隣接間隔までしか識別されず、LR 区間は妥当でない。**

→ **連続な曝露変数が要る。S3 の `HDD35` がここの前提条件である**（前から高優先だったが、根拠が原典で裏付けられた）。

### 2.4 誤差の仮定と、原典自身の留保

本文 §2：$e_{it}$ は iid・平均0・有限分散 $\sigma^2$。**"It is unclear how to extend the results to allow for dynamic models and/or heteroskedastic errors."** 漸近は $T$ 固定・$n\to\infty$。

ただし §4.3 で**自分から切り分けている**：

> While we need the assumption that the errors are iid **for the purposes of constructing confidence intervals for $\gamma$**, it would seem appropriate to **relax this assumption when constructing confidence intervals for the slope coefficients**. If the errors are allowed to be conditionally heteroskedastic, the natural covariance matrix estimator for $\hat\beta$ is [White 型]

さらに応用（§5）で、自分のデータに不均一分散があることを認めた上で：

> the threshold estimates [would be] consistent and the distribution theory of Theorem 1 ... correct **up to a scale effect**, so that asymptotic confidence intervals would still take the form given in Table 3, but would **require a different critical value**

**その臨界値は与えていない。** 結語 §6 でも "Several extensions of our methods would be desirable, including allowing for **heteroskedasticity**, lagged dependent variables, endogenous variables, and random effects."

### 2.5 したがって本稿での設計は §0.2 の表になる

そして**正直に言うべき含意がある**。均衡核155市町村 ＋ 連続化（`HDD35`）＋ クラスター頑健 ＋ 整数グリッド回避を全部積むと、**「Hansen (1999) を適用した」とは言えなくなる**（原典の定理が使えない）。

→ **非Goal「新しい推定量を提案しない」と整合させるなら、卒論では「検定 ＋ $\hat\gamma$ の点推定」までに留め、$\gamma$ の区間は取らない。** それでも **T28 の未決点（11日という切れ目が特別なのか）には答えが出る** —— 切れ目の位置を探索したことを織り込んだ p 値が得られるからで、そこが Hansen から取る本体である。

---

## 3. Trinh et al. (2025) の内容（確認した範囲）

### 3.1 データと定式化

- **ベトナム63省・1987–2016年（30年）＝ 1,890 観測。** 水稲収量（t/ha）、日最高・日最低気温
- スカラー共変量 $L=7$：**時間トレンド・降水・地域ダミー5本**（参照地域 CHR）。"pretty much the same as in [3]"（= Schlenker & Roberts 2009）
- 分布共変量：**日最高気温と日最低気温のヒストグラム（1℃等幅）**
- 交差項：**密度 × 地域**を検定して選び、Tmax × {RRD, NCC} のみ採用 → 組成パラメータ $J=4$（$\beta^{\max}_{RRD}$, $\beta^{\max}_{NCC}$, $\beta^{\max}_{other}$, $\beta^{\min}$）
- 誤差：**i.i.d. ガウス（平均0・分散 $\sigma^2$）**

### 3.2 2つのアプローチ

| | 共変量 | 空間 | 推定 |
|---|---|---|---|
| **scalar-on-composition** | ヒストグラム（組成ベクトル） | 単体・Aitchison 幾何 | **log-ratio 変換（ilr/alr）後に OLS** |
| **scalar-on-density** | 滑らかな密度 | Bayes space $B^2(a,b)$ | **ZB-スプライン基底（compositional splines）後に OLS** |

**どちらもペナルティなし**（§0.4）。密度版だけ、ヒストグラムを密度に直す**前処理**にペナルティ付き平滑化を使う。

**ilr の取り方は任意だが寄与は一意**：

> The choice of any of these transformations correspond to a particular parametrization of the same model but **yield the same result** for the discrete densities contribution when expressed as **a linear combination of the logarithm of the histogram bin frequencies (with a zero sum constraint on the coefficients)**

clr 変換は設計行列を特異にするので**当てはめには使えないが、解釈には使う**。→ **名前の付く対象は clr 係数関数**（「平均気温域に対する相対的な効き」）であって、ilr 座標ではない。

### 3.3 シナリオ

初期密度を**変化方向曲線**（IPCC RCP2.6 由来。1986–2005年比 +1℃）に沿って**摂動**させ、影響を**内積**で測る（§0.5 の式）。分散は Appendix で閉形式（変化関数を階段関数で近似し、ZB-スプラインが $d+1$ 次 B-スプラインの導関数であることを使う）。

結果：scalar-on-density は**全地域で Tmax の影響が正で有意**、Tmin は全地域で有意（CHR と RRD 以外は正）。**scalar-on-density が scalar-on-composition を上回る**（現象のスケールをより正確に捉える）。

### 3.4 本稿から見た評価

**取れるもの**：共変量オブジェクト（分布）、シナリオの定義（方向曲線との内積）、推論の構造（固定ウェイト線形汎関数 → 同一 VCV）。
**取れないもの**：識別（§0.6）。そして**交差項の選び方**（post-selection）。

---

## 4. 卒論に入れること（安い。推定を要さない）

- [ ] **§8.5（展望1段落）に scalar-on-distribution を名前で置く。** TSE WP 1410 として引ける。「気温分布を右辺に入れれば閾値・関数形・日数か度日かが入力から出力に変わるが、本稿はやらない」と書く
- [ ] **§8.3 に限界1行**：本稿は S&R 型の気温ビンを頑健性に使うが、**ビン頻度を $\mathbb{R}^D$ の元として扱っている**。本来は単体上の組成データとして log-ratio 変換を経るべきという指摘がある（Trinh et al. 2025 §1）
- [ ] **§8.3 に限界1行**：**Hansen の枠組みは本稿のパネルにそのまま適用できない**（不均衡・整数曝露・クラスター）。「閾値を推定していない」ことを、やらなかったではなく**原典の前提に照らして出せないもの**として書く
- [ ] **§10 に禁止事項**（§6）
- [ ] **§10 の「ペナルティ付き平滑化を使わない」に射程の限定を足す** —— 禁止の対象はペナルティであって分布共変量ではない（§0.4）

---

## 5. 残作業への追加

### 5.1 S3 を広げる（`HDD35` だけでなく、35℃に切れ目を持つビン格子も作る）

パネルには既に **`obs_bin_12_14` … `obs_bin_38plus`（2℃刻み15本）** が入っている（`c50_bin_*` も）。これを**恒等式の4番目の軸**（気温ビン軸）に使えると考えたが、**使えない**。

**切れ目が偶数なので 35 がない**（`obs_bin_34_36` が 35 を跨ぐ）。したがって

$$D=\text{HD35}\cdot c \ \notin\ \mathrm{span}\{\,n_b\cdot c\,\}$$

となり、**§3.1.1 の成立条件「飽和がプールを張る」を満たさないので恒等式が閉じない。**

→ **S3 を「`HDD35` の構築」から「曝露の作り直し：`HDD35` ＋ 35℃に切れ目を持つビン格子」に広げる。** `Data_cleaning/06phenology_heat.py` の同じ場所の編集で、見返りが2つ増える。

1. **Hansen 用の連続な閾値変数**（§2.3 の Assumption 7・8 が回避できる）
2. **気温ビン軸の恒等式が閉じる** → 「報告されている整備率の緩和効果のうち X% は、**HD35 指標がゼロの重みを与えている気温域の日**に帰属する」が、既存の恒等式・重み・$\theta_Q$ の語彙のまま言える。**閾値ダイヤル（35/34/33 で $\hat\delta$ が 4.4倍動く）という §8.3 の限界を、名前の付いた汚染項に変換できる**

**これは新しい推定量ではなく飽和の軸を1つ増やすだけなので、非Goal に抵触しない**（§3.1.1 の定理の4例目）。

### 5.2 T33：Hansen 型の閾値回帰（卒論。検定 ＋ 点推定まで）

**S3 の後。** 内容は §0.2 の表の1行目・2行目・4行目。

- 用量方向（$q=$ 連続化した曝露）に regime を切る。**年方向には切らない**（§0.1）
- **均衡核155市町村・3,720行**で出し、全標本で確認する（§0.3）
- 検定は $F$ ＋ **市町村ブロック／ワイルド・クラスターのブートストラップ**（$G$ = 209 なので機能する。$G$ = 6 で撤回したのとは別の話）
- スロープの区間はクラスター頑健。**$\gamma$ の LR 区間は出さない**
- **得られるもの：T28 の未決点（11日の切れ目が特別なのか）への答え、および §10 の「反転点を連続値として読まない」3件に対する、探索を織り込んだ p 値**

### 5.3 入れないもの

**scalar-on-distribution の実装は卒論ではやらない。** 技術的な障害はなくなった（§0.4）が、**時間の問題である**。§8.5 に1段落置くのが卒論での扱い。

---

## 6. 禁止事項（§10 に足す）

- [ ] **「Hansen (1999) を適用した」と書かない。** 均衡核・連続化・クラスターの修正を積むと原典の定理（Theorem 1）は使えない。**借りているのは検定統計量と Davies 問題の扱いだけ**である
- [ ] **$\gamma$ の LR 信頼区間を出さない。** Assumption 7（$q$ の連続性）・8（$q_{it}=\gamma$ の排除）に整数 `obs_HD35` が抵触し、クラスターでは臨界値も別である（原典 §5 が「別の臨界値が要る」と書いて与えていない）
- [ ] **Hansen のブートストラップを「iid 前提だからクラスターに替えた」と書かない。** 原典は**最初から個体ごとに残差ベクトルをまとめて再抽出する**ので、個体内相関は許されている。替える理由は**不均衡（ベクトル長の不一致）とクラスター間の分散不均一**であって、系列相関ではない
- [ ] **閾値効果の検定が通ったことを「効果が離散的である」と読まない。** 階段は区分線形スプラインや用量ビンと同じ**関数形の1つ**であって、$\chi^2$ が棄却するのは「$h$ 線形」である（T27 で既に棄却されている）
- [ ] **年方向に regime を切らない**（§0.1）。年の見かけの離散性は用量依存の射影である（T22 §4.2）。切れば §3.1 の交換可能性と T27 のランク落ちに当たる
- [ ] **均衡核の結果を全標本の結果として書かない。** 落ちる54市町村は**平成の大合併の出入りと相関する**（T6 §1.5 と同じ留保）。**ただし HD35 ≥ 11 の観測は 93.1% 残ることを併記する**
- [ ] **「ペナルティ付き平滑化を使わない」を分布共変量一般の禁止として書かない**（§0.4）。log-ratio 変換後の OLS はペナルティを使わないので恒等式が成立する。**禁止の対象はペナルティであって、分布を右辺に入れることではない**
- [ ] **Trinh et al. を「分布を入れれば識別が良くなる」の根拠として引かない。** あの論文は**省FEも年FEもなく、誤差を iid ガウスと置き、交差項を検定して選んでいる**。取れるのは共変量オブジェクトとシナリオの構造であって、識別ではない
- [ ] **Trinh et al. のファイル名の年（2023）を使わない。** TSE WP 1410 は **2025年12月**である。著者名も表紙と本文で揺れているので、**姓は Trinh** として扱う
- [ ] **Hansen (1999) に号（issue）を付けない。** 著者版 PDF にない（Cinelli & Hazlett と同じ扱い）

---

## 7. 修論への含意（被害関数を落とすかの判断）

**検討されている方針：「被害関数の推定は卒論を受けて識別の意味で筋が悪いのでやらない」。**

### 7.1 結論の向きは支持するが、理由を1段入れ替える必要がある

**卒論が示したのは「被害関数の推定が筋が悪い」ではない。** もっと限定的で、だから強い主張である。

- **交差項（修飾効果）の因果的解釈には A3（脱落修飾なし）という別の識別仮定が要り、T26 でそれに値段が付いた**（RV 4.4%、$k$ = 0.97）
- 一方 **$h$ の主効果 ＝ 被害関数そのものは A1（気象ショックの外生性）で守られている**。§3.5 で「擁護できる」と書いている唯一の仮定である

→ **筋が悪いのは「整備率の修飾効果の因果読み」であって、「被害関数の推定」ではない。** 卒論の結論を根拠に被害関数を落とすと、**自分の結果より広く読んでいることになる。**

### 7.2 そして密度共変量版は、卒論の限界を3つ入力から出力に変える

| 卒論の限界（§8.3） | 密度共変量版では |
|---|---|
| 閾値 35/34/33 で $\hat\delta$ が **4.4倍**動く（研究者が回すダイヤル） | **ダイヤルが消える**（全ビンが同時に入る） |
| **日数か度日かが未検証**（S1 §2.1） | **問いが構成的に解消する** |
| 報告式は $Q$ を区別できない（T23・T32。幅 **0.0141 ％pt**） | **$Q$ がモデルに内生的に入る**ので区別できる |

**T23・T32 の RQ4 は「報告式は誰について高温リスクを問うかに答えられない」という否定だが、分布共変量モデルはその構成的な対である。**

### 7.3 実際の分岐は3つで、卒論の資産が一番効くのは A

| 案 | 内容 | 評価 |
|---|---|---|
| **A** | **密度共変量 × 信用できるパネル設計**を主軸にする | **卒論の直系。** estimand 論の延長で、Trinh et al. の識別の穴（§0.6）が貢献になる。恒等式も ilr 後の OLS なのでそのまま移る。TSE 志望とも噛み合う（Thomas-Agnan・Simioni が TSE） |
| B | **構造推定**（Nested Logit / Berry 反転 / Bartik IV）を主軸にし、被害関数は既存推定値を外から持ってくる | `research_portfolio_summary.md` §2 の現行計画 |
| C | B を主軸に、密度版被害関数を期待利潤の部品として使う | 一番野心的で一番重い |

**A と B は競合する。** §2 の修論は作付選択の構造推定で、被害関数はその中の期待利潤の部品である。密度版被害関数を入れると $E[\pi]$ の構成が密度汎関数になり、**Jensen 補正の議論が変わる**。両方を主軸にするのは修論1本には重い。

→ **「被害関数をやるか否か」ではなく「A か B か」が決める問題である。** 判断は文献を一通り見た後。**今日の時点で言えるのは、A は「筋が悪いからやめる」の対象ではなく、卒論が開けた穴にちょうど入るということだけ**である。

---

## 8. 章立てへの反映（**実施済み。2026年12月6日**）

`261102_outline.md` §8.3・§8.5・§10・§11、`261004_goals_and_todo.md` §5・残りの順序、`261023_summary.md` §5.5・§5.6、`research_portfolio_summary.md` に反映した。

**T28・T30・T31・T32 の反映はこれとは別で、まだ未実施である**（4件が同じ節 §6.2.4・§6.2.5・§6.3・§7.3・§10 を触るので一括で当てる）。
