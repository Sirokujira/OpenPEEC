# OpenPEEC

準静的〜フルウェーブ PEEC (部分要素等価回路法) 電気回路ソルバー (C11)。
OpenFDTD の姉妹プロジェクトで、ビルド規約・移植性規則を共有する。

集中定数 MNA + 導体形状からの部分要素抽出 (インダクタンス L / 電位係数 P /
抵抗 R) → 入力インピーダンス Zin(f)。集中定数には伝送線路 (`tline`、TEM 線路を
進行波の関係で組む。Z0/遅延・RLGC・同軸の寸法 `coax` の 3 形) と多導体の伝送線路 (`mtl`、単位長さあたりの L / C / R / Rs / G 行列、または丸線 / 角線の断面の寸法 `mtl_wire` / `mtl_bar`、基板 `mtl_sub`、絶縁被覆 `mtl_coat`、周波数依存の厳密な損失 `mtl_skin`) と、線路の誘電体の因果的な分散 (`tline_diel` / `mtl_diel`) も含む。
導体は丸線 (`wire`) / 角線 (`bar`) (どちらも断面分割で表皮・近接効果) / 面導体 (`plate` = 矩形、
`quad` = 凸四辺形、`disk` = 円板、`tube` = 円筒・円錐台を `quad` に展開。いずれも厚み方向の層分割可)、らせん / 円形ループ (`helix`、直線 `wire` 列に展開)。ほかに無限 PEC 地板 (`groundplane`、
鏡像法)、誘電体ブリック (`dielectric`、Ruehli の過剰容量)、曲面の誘電体 (`dball` / `drod`、表面の束縛電荷、準静的)、
線形の磁性体 (`mball` / `mrod` = 円柱・環状の芯 / `mprism` = 多角形の押し出し : 空隙付き・U 形・E 形・窓の閉じた芯、一定の複素透磁率か Debye / Lorentz 分散か表、準静的。芯の中の B と損失は `corefield` → `core.csv`、Steinmetz の式は `steinmetz`、正弦波でない電流は `corewave`、直流重畳による飽和は `dcbias` + `bsat` / `bhcurve`、μ は物体ごとに 1 つ、`satcells` で場所ごと → `sat.csv`、電流を振った L-I 曲線 (小信号の L、磁束鎖交数、割線の L、磁気エネルギー) は `dcsweep` → `li.csv`、飽和するインダクタの SPICE モデルは `dcspice` → `li.cir`、直流による損失の倍率は `dcloss`、直流の磁界は `dcfield` → `bdc.csv`)、
遠方界後処理 (`farfield` → `far.csv`、平面波併用時は散乱界・RCS `farpw.csv`、`excitation` で多ポートの重み付き励振)、近傍界後処理 (`nearfield` →
`near.csv`、平面波併用時は全界 `nearpw.csv`)、平面波入射 (`planewave` → `pw.csv`、
EMC イミュニティ)、過渡応答 (`transient` → `tran.csv`、掃引の逆 FFT)、
対数掃引 (`frequency ... log`)、縁寄せ格子 (`grading`)、
誘電損 tanδ / 多極 Debye・Lorentz 分散 / 導電性の Drude 項・導電率 σ (`dielectric` の省略可能引数)。
区分線形の電流基底 (`basis = 1`、細線のみ) も選べる。準静的な等価回路を
SPICE ネットリスト (`spice = 1` → `peec.cir`) に書き出せる。
S パラメータは Touchstone 1.1 (`peec.sNp`) に加えて 2.0 (`touchstone = 2` → `peec.ts`) でも書ける。
S の受動性 (最大特異値) と相反性を検査できる (`passivity = 1` → `passivity.csv`)。
掃引した S / Y / Z を共通の極の有理関数に当てはめられる (vector fitting、`vectfit` → `vfit.csv`、相対誤差の重みは `vfweight = 1`)。
Y の有理モデルは遅延込みの SPICE サブサーキットに書ける (`vfspice = 1` → `vfit.cir`)。
S / Y / Z の有理モデルの受動性を全周波数で検査し、受動化もできる (`vfpassive = 1` / `2`)。
有理モデルのステップ / 台形波 / 任意の折れ線 (表、繰り返しも可) の応答を閉形式で計算できる (`vftran` → `vftran.csv`)。
平面波の誘起端子電圧も当てはめられる (`vectfit = N V`)。
逆に Touchstone ファイル (1.1 / 2.0) の S / Y / Z / H / G パラメータ (混合モードも可) を N ポートの素子として読める (`sparam`)。
`capacitance` / `skineffect` / `retardation` / `groundplane` / `farfield` /
`nearfield` / `corefield` / `steinmetz` / `corewave` / `dcbias` / `satcells` / `dcsweep` / `dcspice` / `dcloss` / `dcfield` / `planewave` / `transient` / `basis` / `spice` / `touchstone = 2` / `passivity` / `vectfit` / `vfspice` / `vfpassive` / `vftran` は既定で無効 (キー省略時は従来動作と
完全一致)。

CSV → HDF5 の変換は `tools/peec2h5.py` (numpy + h5py)。**ソルバー本体は
外部ライブラリに依存しない**規約なので、HDF5 はこのスクリプト側に置く。

外部ライブラリに依存しない (C11 + CMake、OpenMP のみ任意)。

**`AGENTS.md`** に同じ規約を単独で読める形でまとめてある (Codex 等、
`CLAUDE.md` / `.claude/rules/` を読まないエージェント向け)。
**規約を変えたら両方直すこと。**

## ビルド / テスト

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j"$(nproc)"

# 回帰 : 解析解・文献値との比較 (MNA / 部分 L / 表皮効果 / 容量 / 遅延 / 角線 /
#        面導体 / 体積セル / パネル / 地板 / 遠方界 / 近傍界 / 誘電体 /
#        対数掃引 /
#        平面波入射 / 過渡応答 / 縁寄せ格子 / Debye・Lorentz 分散 /
#        混合モード S / 散乱遠方界・RCS / 伝送線路 / 区分線形の電流基底 /
#        SPICE 出力の読み戻し / Touchstone 2.0 からの Z の組み直し /
#        S パラメータ素子 / 受動性・相反性 / 有理関数近似)
sh data/sample/peec_check.sh "$PWD/bin/peec" /tmp/peec-check
```

`/check` (ビルド+検証)、`/preflight` (push 前の一括点検)、
`/add-feature` (検証ケース込みの機能追加) のスラッシュコマンドがある。

## ソース構成

| ファイル | 役割 |
|---|---|
| `src/input_data.c` | `.peec` パーサ (key = value) |
| `src/wire.c` | 幾何段 : 電流セル (`p->seg`) と電荷セル (`p->chg`) を作る |
| `src/partial.c` | 幾何二重積分と部分インダクタンス (細線) |
| `src/gpmode.c` | 平行な 2 枚の地板の間の遅延グリーン関数 (導波モードの和、静的な鏡像との差) |
| `src/surface.c` | 面セル (リボン) の幾何二重積分 |
| `src/volume.c` | 体積セル (矩形バー) の Hoer–Love 閉形式 (plate の厚み分割) |
| `src/polygon.c` | 多角形セル (quad/disk パネル) の幾何二重積分 (多角形閉形式) |
| `src/potential.c` | 電位係数 P と節点容量行列 C = P⁻¹ (圧縮時は P の要素評価のみ) |
| `src/dsurf.c` | 曲面の誘電体 (`dball` / `drod`) の表面パネルと、束縛電荷を消去した電位係数 (準静的、立体角の閉形式) |
| `src/msurf.c` | 線形の磁性体 (`mball` / `mrod`) が部分インダクタンスに足す ΔLp (準静的、表面の Galerkin 法のエネルギーの形 = 対称で半正定値、環状の芯の循環) と、磁化が作る場 (平面波の起電力・近傍界・遠方界) |
| `src/prism.c` | 多角形を押し出した磁性体 (`mprism` / `mpath`) の輪郭 (外形と窓) の検査、端面の三角形分割 (耳切り + Delaunay)、窓のまわりの循環の界 (断面の Laplace 問題、1 次の三角形要素) |
| `src/basis.c` | 区分線形の電流基底 (basis = 1) : 傾斜関数の結合 K / X、平面波の右辺・遠方界の項 |
| `src/spice.c` | 準静的な PEEC 等価回路の SPICE ネットリスト出力 (spice = 1 → `peec.cir`) |
| `src/mtl.c` | 多導体の伝送線路 (`mtl`) の特性インピーダンス行列と透過行列 (行列の平方根・指数関数) |
| `src/xsect.c` | `mtl` の L / C / R / Rs 行列を断面の寸法から求める (丸線は多重極展開、角線は境界要素の 2 次元静電界) |
| `src/sparam.c` | Touchstone (1.1 / 2.0) の S / Y / Z / H / G パラメータ素子 (`sparam`) の読み込みと周波数補間 |
| `src/vfit.c` | 有理関数近似 (`vectfit` → `vfit.csv`、Y の SPICE サブサーキット `vfspice` → `vfit.cir`、受動性の検査と受動化 `vfpassive`、vector fitting。最小二乗は Householder QR、極は Hessenberg + 複素 QR 法の固有値) |
| `src/skin.c` | 表皮効果 (丸線は Bessel、角線は合成式)、同軸の芯線・シールドの内部インピーダンス (`tline ... coax`) |
| `src/mna.c` | MNA 番号付けとスタンプ |
| `src/lu.c` | 複素 LU 分解 (部分ピボット) |
| `src/sparse.c` | 疎行列 LU (最小次数順序 + Gilbert-Peierls、前処理の Schur 補元用) |
| `src/iterative.c` | GMRES (acceleration = 1 の掃引 LU 再利用と compression = 1 の行列フリー) |
| `src/hmatrix.c` | Lp / P の H 行列圧縮 (クラスタツリー + ACA、compression = 1) |
| `src/precond.c` | 葉ブロック消去 + 回路 Schur 補元の前処理 (compression = 1) |
| `src/solve.c` | 周波数掃引 |
| `src/output.c` | `peec.log` の表、`zin.csv`、Touchstone `peec.sNp` / 2.0 `peec.ts`、受動性 `passivity.csv`、混合モード `mixed.csv`、`dist.csv` |
| `src/farfield.c` | 遠方界後処理 (`farfield` → `far.csv`、D / G / 放射効率。平面波の散乱界・RCS・光学定理 → `farpw.csv`) |
| `src/nearfield.c` | 近傍界後処理 (`nearfield` → `near.csv` / 平面波の全界 `nearpw.csv`、E / H の遅延ポテンシャル)。芯の中の B と磁気損失 `corefield` → `core.csv` |
| `src/igse.c` | 正弦波でない電流の芯の損失 (`corewave`、iGSE。折れ線の B(t) の閉形式とマイナーループの分離) |
| `src/sat.c` | 直流重畳による芯の飽和 (`dcbias`、B-H 曲線 `bsat` / `bhcurve`、物体ごとに 1 つの μ の動作点の反復と微分透磁率、L-I 曲線 `dcsweep` → `li.csv`、その SPICE モデル `dcspice` → `li.cir`) |
| `src/satv.c` | 場所ごとの飽和 (`satcells` → `sat.csv`。三角柱の要素ごとの H、面の磁位を未知数にした Newton 法、動作点の Hessian による小信号の ΔLp、まわりの場と平面波の荷重) |
| `src/transient.c` | 過渡応答 (`transient` → `tran.csv`、掃引の逆フーリエ変換。有理モデルの時間応答 `vftran` → `vftran.csv`) |
| `tools/peec2h5.py` | CSV → HDF5 変換 (本体の依存を増やさないための外付け) |
| `tools/basis_study.py` | 電流基底の次数の検討 (純 Python の独立実装。basis = 1 の検証の参照値) |
| `tools/vie_core.py` | C 形・E 形・窓の閉じた芯の ΔL の独立実装 (体積積分方程式と断面の差分法、numpy。`mprism` の検証の参照値。`sat` で飽和した E 形の芯、`satcells` の参照値) |

## 詳細な規則

作業対象のファイルに応じて `.claude/rules/` が自動で読み込まれる。
先に目を通しておくべきもの:

- `.claude/rules/portability.md` — MSVC で実際に踏んだ落とし穴
  (VLA 禁止 / OpenMP インデックス事前宣言 / `<complex.h>` 不可 など)。
  編集のたびに `.claude/hooks/check-portability.sh` が自動検査する。
- `.claude/rules/physics-invariants.md` — **壊すと結果が静かに狂う 29 個の
  不変条件**と、その番人になっている検証判定の対応。幾何積分・セル構成・
  MNA・圧縮経路に触る前に必読。
- `.claude/rules/validation.md` — 入力キーの後方互換規則と、検証ケースの
  作り方 (期待値はコードと独立な出所にすること)。

## 設計の規則

- グローバル変数は使わない。状態は `peec_t` コンテキスト構造体 1 個を
  main で確保して関数に渡す。
- 新機能には data/sample/ の解析解付き検証ケースを追加し、
  `peec_check.sh` に判定を足す (CI 3 OS で自動実行される)。
- 新たに踏んだ移植性の落とし穴は `.claude/rules/portability.md` に、
  新たな不変条件は `.claude/rules/physics-invariants.md` に追記する。

## CI

`.github/workflows/ci.yml`: Linux / macOS / Windows (MSVC + Ninja) の 3 OS +
`sanitize` (Linux, ASan + UBSan)。検証スクリプトは全ジョブとも同一の
`data/sample/peec_check.sh` を `shell: bash` (Windows は Git Bash) で実行する。
タグ `v*` push で Release にバイナリ添付。

`sanitize` ジョブは LeakSanitizer を有効にして同じ検証を流す。**確保した
メモリは `peec_free()` (src/input_data.c) で必ず解放すること** — `peec_t` に
新しい動的配列メンバを足したらここにも足す。忘れるとこのジョブが落ちる。
密行列 (`lp` / `cmat`) が規模に比例して増えるので実用上も効く。

## 多ポート解析

`port` を複数書くと Z 行列 (ポート j に 1A 注入、他ポート開放) と S 行列
(電力波の定義、`solve.c` の `z_to_s()`) を求め、`peec.log` の表と
Touchstone `peec.sNp` に出力する。基準抵抗はポートごとに指定できるが、
Touchstone 1.1 は 1 個しか記録できないので port#1 の値を書いて注記する。
`touchstone = 2` で Touchstone 2.0 の `peec.ts` も書き、全ポートの基準抵抗を
`[Reference]` に記録する (`output_touchstone2()`、データは行優先、2 ポートは
`[Two-Port Data Order] 12_21`)。
2 ポートだけ Touchstone の列順が S11 S21 S12 S22 と転置になる (仕様)。
`sparam` で読むときも同じ規約 (1.1 の 2 ポートは列優先、2.0 は
`[Two-Port Data Order]`、基準抵抗はポートごと) で、書いた S を読み戻すと
同じ値になる (`peec_check.sh` の往復の判定、不変条件 25)。

`mixedmode = p1 n1 [p2 n2 ...]` を書くと単端 S を直交行列 M で組み替えた
混合モード S_mm = M S Mᵀ (差動 / 同相) を `mixed.csv` と `peec.log` に出す
(`output.c` の `output_mixed()`、不変条件 19)。対の 2 ポートの z0 は等しく
なければならない (差動 2·z0 / 同相 z0/2 の基準が定義できるのはその場合だけ)。

## 並列化とスレッド数不変性

OpenMP で並列化しているのは `lp_fill` (partial.c)、`pot_fill` (potential.c)、
`lu_decomp` の残余行列更新 (lu.c)、GMRES の行列ベクトル積 (iterative.c)、
H 行列のブロック充填と matvec (hmatrix.c)、前処理の葉 LU (precond.c)、
近傍界と芯の中の B の観測点ループ (nearfield.c)、角線の断面 (`mtl_bar` + `mtl_skin`、xsect.c)、誘電体の表面パネル (dsurf.c)、磁性体の表面 (msurf.c) と体積要素 (satv.c) の 11 箇所。**いずれも要素・行・ブロック・
観測点ごとに独立で、順序依存の加算 (リダクション) を持たない**
(GMRES の内積・Gram-Schmidt は直列。H 行列の
matvec は葉行クラスタ = 出力の互いに素な区間ごとに並列化し、区間内の
ブロック加算順は固定) ため、スレッド数を変えても結果はビット単位で一致する。
`peec_check.sh` が `-n 1` と `-n 4` の `zin.csv` / `near.csv` / `nearpw.csv` 完全一致を
判定しているので、リダクションを持つ並列化を足すとここが落ちる。
その場合は「一致する」という README の主張ごと見直すこと。

疎行列 LU (sparse.c、前処理の Schur 補元) は**全体が直列**。GMRES の前処理
として固定の順序で呼ばれるだけなので、ここはスレッド数不変性の心配が無い。

**ブロックの行区間は木の階層をまたいで重なる**ことに注意 : 行クラスタ単位で
matvec を並列化すると複数スレッドが y の同じ要素を read-modify-write して
静かに寄与を落とす (実際に踏んだ : 相対誤差 ~0.5 が実行ごとに変わる)。
並列の単位は必ず葉 ([0, n) を重複なく分割する) にすること。

MSVC の OpenMP 2.0 はループ内でのインデックス宣言を許さない (C3015) ので、
新しい `#pragma omp parallel for` を書くときはループ変数を事前宣言する。
