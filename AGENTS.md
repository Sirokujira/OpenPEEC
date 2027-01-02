# AGENTS.md — OpenPEEC

準静的〜フルウェーブ PEEC (部分要素等価回路法) 電気回路ソルバー (C11)。
[OpenFDTD](https://github.com/Sirokujira/OpenFDTD) の姉妹プロジェクトで、
ビルド規約・移植性規則を共有する。**外部数値ライブラリに依存しない**
(C11 + CMake、OpenMP のみ任意)。

集中定数 MNA + 導体形状からの部分要素抽出 (インダクタンス L / 電位係数 P /
抵抗 R) → 入力インピーダンス Zin(f)、Z / S 行列、電流・電荷分布、遠方界。
集中定数には伝送線路 (`tline`、TEM 線路を進行波の関係で組む。Z0/遅延・RLGC・同軸の寸法 `coax` の 3 形) と多導体の伝送線路 (`mtl`、単位長さあたりの L / C / R / Rs / G 行列、または丸線 / 角線の断面の寸法 `mtl_wire` / `mtl_bar`、基板 `mtl_sub`、絶縁被覆 `mtl_coat`、周波数依存の厳密な損失 `mtl_skin`) と、線路の誘電体の因果的な分散 (`tline_diel` / `mtl_diel`) も含む。
導体は丸線 (`wire`) / 角線 (`bar`) / 面導体 (`plate` = 矩形、`quad` = 凸四辺形、
`disk` = 円板、`tube` = 円筒・円錐台を `quad` に展開)、らせん / 円形ループ (`helix`、直線 `wire` 列に展開)。`plate` は `分割数t` (省略時 1) を 2 以上にすると厚み方向にも
分割し、体積セル (矩形バー) として厚み方向の電流分布 (表皮効果) を解く。
ほかに無限 PEC 地板 (`groundplane`、鏡像法)、曲面の誘電体 (`dball` / `drod`、準静的)、線形の磁性体 (`mball` / `mrod` = 円柱・環状の芯 / `mprism` = 多角形の押し出し : 空隙付き・U 形・E 形の芯、準静的。芯の中の B と損失は `corefield` → `core.csv`、Steinmetz の式は `steinmetz`、正弦波でない電流は `corewave`、直流重畳による飽和は `dcbias` + `bsat` / `bhcurve`、μ は物体ごとに 1 つ、`satcells` で場所ごと → `sat.csv`、電流を振った L-I 曲線 (小信号の L、磁束鎖交数、割線の L、磁気エネルギー) は `dcsweep` → `li.csv`、飽和するインダクタの SPICE モデルは `dcspice` → `li.cir`、直流による損失の倍率は `dcloss`、直流の磁界は `dcfield` → `bdc.csv`)、誘電体ブリック (`dielectric`、
Ruehli の過剰容量)、遠方界後処理 (`farfield` → `far.csv`、平面波併用時は散乱界・RCS `farpw.csv`)、近傍界後処理
(`nearfield` → `near.csv`、平面波併用時は全界 `nearpw.csv`)、平面波入射
(`planewave` → `pw.csv`、EMC イミュニティ)、過渡応答 (`transient` →
`tran.csv`、掃引の逆フーリエ変換)、対数掃引 (`frequency ... log`)。
いずれもキー省略時は無効 (従来動作と完全一致)。

CSV → HDF5 の変換は `tools/peec2h5.py` (numpy + h5py)。**ソルバー本体は
外部ライブラリに依存しない**規約 (下記 8) を守るため、HDF5 はスクリプト側に
置いてある。ビルド・CI には一切影響しない。

> このファイルは Claude Code 用の `CLAUDE.md` / `.claude/rules/*.md` と同じ内容を
> 単独で読めるようまとめたもの。**片方だけ直すと食い違うので、規約を変えたら
> 両方直すこと。**

## ビルドとテスト

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j"$(nproc)"

# 検証 (解析解・文献値との比較、572 判定)
sh data/sample/peec_check.sh "$PWD/bin/peec" /tmp/peec-check

# メモリ健全性 (CI の sanitize ジョブと同じ)
cmake -B build-san -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_C_FLAGS="-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all" \
  -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
cmake --build build-san -j"$(nproc)"
ASAN_OPTIONS=detect_leaks=1 sh data/sample/peec_check.sh "$PWD/bin/peec" /tmp/peec-san
```

**変更したら必ず `peec_check.sh` を通すこと。** 572 判定すべて OK (h5py が
無い環境の `peec2h5 converter` だけは SKIP) でなければ完了ではない。
「実行が通る」だけでは不十分で、この検証群が物理の番人になっている。

計測時の注意 : ソルバーが失敗すると `zin.csv` / `peec.log` は**前回の実行結果が
残る**。自前で値を読むときは先に `grep "normal end" peec.log` を確認すること
(`peec_check.sh` の `run()` は確認している)。これを怠って誤った結論を出した実例がある。

## ソース構成

| ファイル | 役割 |
|---|---|
| `src/input_data.c` | `.peec` パーサ (`key = value`) と `peec_free()` |
| `src/wire.c` | 幾何段 : 電流セル (`p->seg`) と電荷セル (`p->chg`) を作る |
| `src/partial.c` | 幾何二重積分と部分インダクタンス (細線) |
| `src/gpmode.c` | 平行な 2 枚の地板の間の遅延グリーン関数 (導波モードの和、静的な鏡像との差) |
| `src/surface.c` | 面セル (リボン) の幾何二重積分 |
| `src/volume.c` | 体積セル (矩形バー) の Hoer–Love 閉形式 (plate の厚み分割) |
| `src/polygon.c` | 多角形セル (quad/disk パネル) の幾何二重積分 (多角形閉形式) |
| `src/potential.c` | 電位係数 P と節点容量行列 C = P⁻¹ |
| `src/dsurf.c` | 曲面の誘電体 (`dball` / `drod`) の表面の束縛電荷を消去した電位係数 (準静的) |
| `src/msurf.c` | 線形の磁性体 (`mball` / `mrod`) が部分インダクタンスに足す ΔLp (準静的、表面の Galerkin 法のエネルギーの形、環状の芯の循環) と、磁化が作る場 (平面波・近傍界・遠方界) |
| `src/prism.c` | 多角形を押し出した磁性体 (`mprism` / `mpath`) の輪郭 (外形と窓) の検査、端面の三角形分割 (耳切り + Delaunay)、窓のまわりの循環の界 (断面の Laplace 問題、1 次の三角形要素) |
| `src/basis.c` | 区分線形の電流基底 (basis = 1) の結合 K / X、平面波の右辺と遠方界の傾斜関数の項 |
| `src/spice.c` | 準静的な PEEC 等価回路の SPICE ネットリスト出力 (spice = 1 → peec.cir) |
| `src/mtl.c` | 多導体の伝送線路 (mtl) の特性インピーダンス行列と透過行列 (行列の平方根・指数関数) |
| `src/xsect.c` | mtl の L / C / R / Rs 行列を断面の寸法から求める (丸線は多重極展開、角線は境界要素の 2 次元静電界) |
| `src/sparam.c` | Touchstone (1.1 / 2.0) の S / Y / Z / H / G パラメータ素子 (sparam) の読み込みと周波数補間 |
| `src/vfit.c` | 有理関数近似 (vectfit → vfit.csv、Y の SPICE サブサーキット vfspice → vfit.cir、受動性の検査と受動化 vfpassive、vector fitting : 緩和版 + fast VF、Householder QR と Hessenberg + 複素 QR 法の固有値) |
| `src/skin.c` | 表皮効果 (丸線は Bessel、角線は合成式)、同軸の芯線・シールドの内部インピーダンス (`tline ... coax`) |
| `src/mna.c` | MNA 番号付けとスタンプ |
| `src/lu.c` | 複素 LU 分解 (部分ピボット) |
| `src/sparse.c` | 疎行列 LU (最小次数順序 + Gilbert-Peierls、前処理の Schur 補元用) |
| `src/iterative.c` | GMRES (acceleration = 1 の掃引 LU 再利用と compression = 1 の行列フリー) |
| `src/hmatrix.c` | Lp / P の H 行列圧縮 (クラスタツリー + ACA、compression = 1) |
| `src/precond.c` | 葉ブロック消去 + 回路 Schur 補元の前処理 (compression = 1) |
| `src/solve.c` | 周波数掃引、Z → S 変換 |
| `src/output.c` | `peec.log` の表、`zin.csv`、Touchstone `peec.sNp` / 2.0 `peec.ts`、受動性 `passivity.csv`、混合モード `mixed.csv`、`dist.csv` |
| `src/farfield.c` | 遠方界後処理 (`farfield` → `far.csv`、D / G / 放射効率。平面波の散乱界・RCS・光学定理 → `farpw.csv`) |
| `src/nearfield.c` | 近傍界後処理 (`nearfield` → `near.csv` / 平面波の全界 `nearpw.csv`、E / H の遅延ポテンシャル)。芯の中の B と磁気損失 `corefield` → `core.csv` |
| `src/igse.c` | 正弦波でない電流の芯の損失 (`corewave`、iGSE。折れ線の B(t) の閉形式とマイナーループの分離) |
| `src/sat.c` | 直流重畳による芯の飽和 (`dcbias`、B-H 曲線 `bsat` / `bhcurve`、物体ごとに 1 つの μ の動作点の反復と微分透磁率、L-I 曲線 `dcsweep` → `li.csv`、その SPICE モデル `dcspice` → `li.cir`) |
| `src/satv.c` | 場所ごとの飽和 (`satcells` → `sat.csv`。三角柱の要素ごとの H、面の磁位を未知数にした Newton 法、動作点の Hessian による小信号の ΔLp、まわりの場と平面波の荷重) |
| `src/transient.c` | 過渡応答 (`transient` → `tran.csv`、掃引の逆フーリエ変換。有理モデルの時間応答 `vftran` → `vftran.csv`) |
| `tools/peec2h5.py` | CSV → HDF5 変換 (本体の依存を増やさないための外付け) |
| `tools/basis_study.py` | 電流基底の次数の検討 (純 Python の独立実装。basis = 1 の検証の参照値) |
| `tools/vie_core.py` | C 形・E 形・窓の閉じた芯の ΔL の独立実装 (体積積分方程式と断面の差分法、numpy。`mprism` の検証の参照値) |

状態はグローバル変数ではなく `peec_t` コンテキスト構造体 1 個を main で
確保して関数に渡す。

## 移植性の絶対規則 (Windows/MSVC で実際に踏んだもの)

Linux/macOS では通るが Windows で落ちるものだけを挙げる。

1. **C99 VLA 禁止** (MSVC C2057/C2466)。`malloc` + `a[i * n + j]` のフラット配列。
2. **OpenMP for のインデックスは事前宣言する** (MSVC C3015)。MSVC の OpenMP は
   2.0 相当で `#pragma omp parallel for` の直後に `for (int i = ...)` と書けない。
   `int i;` を前置して `for (i = ...)` にする。
3. **C99 `<complex.h>` は使わない** (MSVC 非準拠)。`include/complex.h` の
   `d_complex_t` と `d_add` / `d_mul` / `d_div` / `d_inv` を使う。
4. **float\* / double\* の取り違え禁止**。配列の実型と読み出しポインタ型の不一致は
   Windows で 0xC0000005 クラッシュする (glibc は偶然耐えるので Linux では出ない)。
5. libm リンクは CMake の `MATH_LIB` 変数経由 (Windows に m.lib は無い)。
6. MSVC フラグは CMakeLists の既存ブロックに従う
   (`/utf-8`, `_USE_MATH_DEFINES`, `_CRT_SECURE_NO_WARNINGS`)。
7. 数学・物理定数は `peec.h` の自前マクロ (`PI` / `EPS0` / `MU0` / `C0`) を使う。
8. **外部ライブラリを追加しない**。OpenMP のみ任意依存で `#ifdef _OPENMP` でガードする。
   これは**ソルバー本体 (`src/`, `include/`, `CMakeLists.txt`) の規則**。
   `tools/` の後処理スクリプトは対象外で、そこでなら numpy / h5py 等を使ってよい
   (`tools/peec2h5.py` の HDF5 出力がこれ)。ビルドと CI に影響しないことが条件。

GCC の最適化で踏んだもの (Linux CI) :

9. **FMA 縮約は切る (`-ffp-contract=off`、CMakeLists の GNU ブロック)**。
   ubuntu-26.04 ランナーの GCC 15.2 は既定で `-march=x86-64-v3` (AVX2 + FMA)
   になり、`-O2` 以上の SLP ベクトル化が farfield.c の `ff_nvec()` を誤って
   コンパイルした (far.csv / farpw.csv が丸め誤差ではなく狂う。Debug の
   sanitize・macOS・Windows・ローカル GCC 13/14・clang はすべて通る)。
   `-ffp-contract=off` / `-fno-tree-slp-vectorize` / FMA なしの `-march` の
   どれでも直る。縮約を切ると結果が FMA の有無に依存しなくなり、FMA の無い
   既定の x86-64 では出力がバイト一致のまま。Linux だけ落ちたら既定の -march
   (`gcc -Q --help=target | grep march`) を確かめ、CI 上でファイル単位の `-O0`
   とフラグ単位の切り分けを回す。

`.claude/hooks/check-portability.sh` が (1)(2)(3) を機械的に検査する。
Codex から使う場合も `sh .claude/hooks/check-portability.sh` を直接叩ける。

## 壊してはいけない不変条件

どれも「壊れても実行は通るが結果が静かに狂う」種類のもの。括弧内が番人の判定名。

1. **幾何カーネルの統一** — `neumann_pair()` / `neumann_self()` は同一の細線縮約
   カーネル `R = sqrt(|dr|² + a²)` を使う。これにより `Σᵢⱼ Iᵢⱼ = I_self(全長)` が
   厳密に成立し、合計インダクタンスが分割数に依存しなくなる。片方の項だけ
   正則化を変えると両方が静かに劣化する。
   (`wire L (ndiv=1)` / `wire L (ndiv=8)` / `wire Ctotal`)
2. **静的部と遅延補正部で評価法を揃える** — 放射抵抗は L 項と P 項の大きな値
   どうしの差として現れる。片方だけ中点近似に切り替えるとその差が汚染される。
   平行でない近接対の静的部に点数を固定した求積を使わない (平行からわずかに傾くと L が 13〜52 % 飛ぶ)。
   `skew_pair()` (内側は解析式、外側は特異点までの距離で適応分割、引数の順序によらずビット一致) を準静的・遅延の
   両方で使う。(`short dipole R_rad` / `dipole Rin at res.` / `skew -> parallel` / `skew L (ndiv 1 = 40)`)
3. **容量ありのとき実ノードを接地しない** — 容量の電位基準は無限遠。実ノードを
   接地すると電荷が無限遠へ逃げる経路ができ、遅延ありで放射抵抗の打ち消し
   (`Σq = 0`) が壊れて **Rin が負になる** (実際に踏んだ: 微小ダイポールで −23 Ω)。
   `mna_numbering()` は `capacitance = 1` のとき基準を必ずノード 0 にする。
   例外は地板 (`groundplane`) があるとき : 鏡像電荷 −q が総電荷の保存を自動で
   満たすため、ノード 0 (= 地板電位) にポートを繋いでよい (モノポール給電)。
   (`short dipole R_rad` / `monopole Rin at res.`)
4. **面セルの幅による規格化** — 面導体セルは `Î = (1/(w₁w₂))∬∬dS dS′/R` を返す。
   w→0 で細線の式に一致するので `Lp` と `P` の式を細線と共有できる。
   (`strip L (surface)`)
5. **電荷セルは幾何段で明示的に作る** — 面導体で「電流セルの半分」から電荷セルを
   導出すると面内 2 方向ぶん二重計上になる。(`plate C (extrapolated)`)
6. **体積カーネルのゼロ引数ガードと加法性** — Hoer–Love の原始関数 `hl_F(x,y,z)`
   (volume.c) では、引数が 0 のとき**係数が消える項だけ**を 0 にする。`F(0,y,z)` は
   x を因子に持つ項が消えるだけで残りは有限に残る。「引数に 0 があるから」と
   F 全体を 0 にすると自己項が約 38 倍ずれ、重なり配置への移行が不連続になる
   (実際に踏んだ)。対数項は `asinh` 形で書く (`log((x+R)/√(y²+z²))` は x < 0 で
   桁落ち)。正しく実装すると体積分割の部分和が全体に一致する加法性が機械精度で
   成り立つ。また体積セルの厚み方向再配分は Lp 行列が陽に解くので、`zint_seg()`
   は体積セルに表皮効果の合成式を適用しない (二重計上)。
   bar の断面分割 (`分割数w 分割数t`) も同じ体積セルで、区間の両端ノードを共有する。
   丸線の断面分割 (`wire` の `断面分割数` n) も同じで、n × n 格子のうち中心が円内の
   セルを残し、総面積が πa² になるよう格子間隔を伸縮する (DC 抵抗が厳密)。
   Hoer–Love の交代和は条件数 ~ (区間長/セル幅)³ なので、区間長はセル幅の数百倍
   以下にする (座標の丸めの差 1e-16 が L に 1e-7 で出る)。
   (`thick plate L (Grover)` / `thick plate R (ndivt=1/2)` / `slab skin ratio (extr.)` /
   `bar sub L (Grover)` / `bar sub L (10x4 = 5x2)` / `bar slab = plate slab` /
   `round sub skin c_iso` / `round sub prox c_prox` / `round sub skin x=2` /
   `round sub L internal` / `round sub image = pair`)
7. **多角形セルの規格化と桁落ちフリーの対数項** — パネル (quad/disk) のセルは
   `w̄ = 面積/len` で規格化する ((4) の一般化。`len·w̄ = 面積` なので P の式は
   共通のまま)。`poly_potential()` の対数項は l < 0 の側を恒等式
   `R + l = R0²/(R − l)` で計算する。素朴な和は隣接セルの求積点が共有辺の
   延長線近傍に乗ると 0 になり、log が inf → MNA で NaN になる (実際に踏んだ)。
   DC 抵抗は構造四辺形格子の双対幅から取る (重なりのない三角形辺基底は一様流の
   散逸を約 2 倍に過大評価するので使わない)。断面が plate と同じ幾何量
   (双対幅 × 厚さ) なので、**表皮効果も plate と同じ合成式を適用する** —
   合成式の DC 極限は `s->res` に厳密に一致するので不連続は生じない。適用
   しないでいると厚み方向の表皮効果が丸ごと落ちる (1 GHz・厚さ 0.1 mm の
   銅シートで −24% だった)。
   (`quad sheet Rin (DC)` / `quad sheet L vs plate` / `quad sheet R vs plate (HF)` /
   `quad sheet R (skin at DC)` / `disk C (extrapolated)` / `annulus Rin (DC)`)
8. **鏡像の符号規約 (groundplane)** — 鏡像セルは幾何鏡像 (`seg_image()`,
   partial.c)。Lp は `(t₁·t₂′) I(s₁, M s₂)` を**減算** (= 鏡像電流の
   面に平行な成分反転・垂直成分保存)、P は鏡像電荷 −q の相互項を減算、
   **自己項 (対角) も自分の鏡像との相互項を引く**。遠方界・近傍界・平面波の
   反射波も同じ規約 (鏡像位置 + t′ + 電流 −I)。M は等長変換かつ対合なので
   行列の対称性は保たれる。直交する複数の面 (3 枚まで) では面の部分集合
   m ごとに鏡像が 1 つで、符号は (−1)^|m| (`gp_sign()`。2 回反射した鏡像は
   **加算**)。平行な 2 面 (1 組) は、近い鏡像を 1 つずつ、遠い鏡像を倍々の区間の
   Gauss 求積で足す (重みは `gp_sign` に入る)。遅延ありでは鏡像を
   静的 (kw = 0) のまま足し、G(k) − G(0) を導波モードの和 (gpmode.c) で足す。垂直な電流は遅延ありのときだけ。
   斜めの面は反射の群の表 (`gp_group()`) を使う。鏡像の番号 m はビットではなくなるので、m の
   ビットを直接見るコードを増やさない (`oblique gp = rotated` / `oblique gp E tang H norm` / `wedge 60 L (5 images)`)。
   (`2 planes L (series)` / `2 planes Z0 (exact)` / `2 planes guard` / `plates post Z (Hankel)` /
   `plates horizontal Z21` / `plates TEM velocity` / `plates low f = static`)
   (`wire-gp L (images)` / `wire-gp C (to plane)` / `monopole = dipole/2` —
   モノポール = ダイポール/2 が全符号を同時に判定する。
   面に載ったブリックは、面上の節点をノード 0 にし、その電荷セルと両端が同じ面にある枝を作らない (鏡像と
   合わせて奇対称)。面内に寝た面導体は接地してセルを作らない。面上のノード番号は `ground_id()` (wire.c) が
   0 に書き換える : 素子の種類を足したらここにも足す。導体と共有する節点にはブリックの電荷セルを作らない
   (導体の電荷がブリックの大きなセルに広がり、εr → 1 でも導体だけに戻らない : `brick er -> 1 = none`)。体積セルと細線・リボンの M は
   体積セルの厚み方向にも平均する (無視すると 2 倍になり Lp が正定値でなくなる : `spice wire in brick M`)。
   向かい合う導体に対してセルが粗いと L が黙って数倍になるので `mesh_warn()` (wire.c) が警告する。多角形セルは `wv` を
   持たない (0) ので、面の向きは `face_frame()` で頂点から求める (`coarse mesh warning`)
   (`brick on gp = mirror` / `brick in a gp corner` / `node number on gp` / `plate in the gp plane`)。複数面は
   `corner3 L (7 images)` / `corner3 C (2 cells)` / `x-plane dipole far` /
   `monopole x-plane = z` / コーナーの `recip`)
9. **誘電体は εr* − 1 だけを枝に載せる (二重計上禁止)** — 真空 (ε0) は電位
   係数 P が受け持ち、誘電体の枝は複素比誘電率 εr* = εr(1 − j tanδ) の
   **過剰分だけ**を持つ : `Y = jωε0(εr*−1)A/len = ω(gexc + j cexc)`、
   枝は Z = 1/Y (mna.c が `seg->diel` を見る。skin は適用しない)。
   εr = 1 のブリックは**セルを作らない** (作ると 1/(jω·0) で NaN。
   スキップすれば真空と bit 一致)。tanδ = 0 なら Z = −j/(ωC_e) で従来と一致。
   周波数分散 (多極 Debye / Lorentz、npole > 0) も同じ原則で、`zint_diel()`
   (mna.c) が周波数ごとの εr*(f) から過剰分だけを組む。定数 tanδ と分散の
   併用は損失の二重計上なので入力検証で拒否する。Lorentz 極
   Δε f0²/(f0²−f²+jfg) は分母の虚部が +jfg (e^{jωt} 規約で因果的・損失側)。
   導電性の Drude 項 −fp²/(f²−jfg) と導電率 −jσ/(ωε0) は直流で発散するので
   直流極限の和 ε∞ + ΣΔε = εr に入れない (Y は直流で σA/len に収まる)。
   導電性があれば εr = 1 でもセルを作る。
   (`dielectric dC (pp)` / `dielectric epsr=1 noop` / `dielectric G (tand)` /
   `dielectric tand=0 noop` / `debye dY (3 freqs)` / `lorentz dY (5 freqs)` /
   `lorentz+debye dY` / `drude dY (5 freqs)` / `sigma dY (5 freqs)` /
   `sigma brick (epsr=1) G`)
10. **遠方界の規格化とポインティング整合** — r E = −j(ωμ0/4π)[N − (N·r̂)r̂]、
    U = |rE|²/(2η0)。係数を触るとパターン (D) は変わらず**効率だけが静かに
    狂う**ため、Prad = ∮U dΩ が Pin = Re(Zin)/2 と一致することが番人になる。
    (`dipole ff efficiency` / `short dipole D` / `monopole D = 2 x dipole`)
11. **送信と受信は相反定理で結ばれている** — 平面波入射 (`mna_rhs_planewave`)
    と遠方界 (`farfield.c`) は独立な実装だが、離散化した系でも
    `l_eff = rE·2λ/(−jη0)`、`Voc = −E0(ê·l_eff)` が厳密に成り立つ。符号 (−) は
    ポート規約 (n1 に +1A 注入 vs Voc = v(n1)−v(n2)) によるもので、**角度・
    偏波によらず厳密に −1 倍**になる (バグなら一定倍率にならない)。両者は
    位相規約・sinc 積分・偏波ベクトル・鏡像規約を共有しているので、片方だけ
    触ると必ず落ちる。幅のあるセルの幅方向の sinc は `pw_emf()` と `ff_nvec()` の両方に掛け、
    前方散乱振幅にはパターンと同じ項を全部足す (`recip plate` / `basis=1 lossless`)。(`recip ...` 6 通り / `dipole pw leff` / `loop pw |Voc|`)
12. **過渡応答は exp(+jωt) 規約と等間隔掃引に依存する** — `transient.c` の
    合成はコードベース全体の exp(+jωt) 規約 (inductor が +jωL) と一致して
    いる必要がある。**純抵抗の判定は S11 が実数なので共役の取り違えを検出
    できない**ため、周波数依存のあるケースが要る (微小ループは Voc ∝ jω な
    ので時間波形が励振の微分になり、共役を誤ると符号が反転する)。掃引は
    f_k = k·df でなければ時間軸が定義できず、`tran_check()` が検査して
    対数掃引を拒否する。DC 項は実数条件のもとで下 2 点から線形補外。
    (`loop transient (d/dt)` / `tdr R=...` 4 通り / `transient sweep guard`)
13. **非一様格子の幾何は格子座標の隣接中点 (双対区間) から導く** — 縁寄せ
    格子 (`grading = 1`) の plate はセル幅・中心・電荷セルを格子座標配列の
    隣接中点 [lo, hi] から導く (Σwid = 全幅が厳密で DC 抵抗の厳密性が保た
    れる)。quad/disk は `panel_node()` のパラメータ変換だけで全幾何が整合。
    `node =` で格子点に繋ぐ入力は縁寄せ後の座標に置くこと — 座標が食い違うと
    nodetol マージが外れて**接続が静かに切れる** (quad 1 スクエアで +46%、
    実際に踏んだ)。(`graded quad Rin (DC)` / `graded quad L vs plate` /
    `graded thick plate R` / `graded8 beats uniform16`)
14. **圧縮経路 (`compression = 1`) は密経路と同じ要素評価を共有する** —
    Lp は `lp_entry()`、P は `pot_entry()` の 1 箇所だけで評価し、求積の
    次数が引数順に依存する (不変条件 13) ため添字を上三角に正規化する。
    H 行列の matvec は**葉**単位で並列化する ([0,n) を重複なく分割する)。
    木の階層をまたぐ行区間で並列化すると複数スレッドが y の同じ要素を
    read-modify-write して静かに寄与を落とす (実際に踏んだ)。
    (`compress wire L` / `compress plate Rin` / `compress thread invar.`)
15. **圧縮の容量性 PEEC は電荷を陽な未知数にする** — 節点容量 C = P⁻¹ は
    作らず、「KCL に +jωq」「電荷行に Pq − v = 0」と組む。電荷行から
    q = P⁻¹v なので密経路と厳密に同じ系。符号を取り違えると Xin が反転する。
    近似が入らない規模で両経路の Zin がビット一致することが最強の判定。
    (`compress cap Rin` / `compress cap L` / `compress cap exact`)
16. **前処理の Schur 補元は疎に持ち、厳密に分解する** — 疎にするのは格納と
    分解だけで前処理そのものは変えない (近似 ILU ではない) ので、GMRES の
    反復数も収束先も変わらない。最小次数の消去グラフを作るとき **A + A^T の
    重複辺を必ず潰す** — (i,j) と (j,i) が両方あると次数が 2 倍に膨らみ、
    次数バケット `head[deg]` (長さ n+1) を突き抜けて隣の確保領域を壊す
    (実際に踏んだ : n=18 で `adj[0].len = 34`、ASan では再現せず)。
    MNA には対角が構造的にゼロの行 (電圧源の枝電流) があるので、閾値
    ピボットは非対角へ落ちられること。
    (`compress schur Rin` / `compress schur L` / `compress cap exact`)
17. **近傍界は解と同じ規約・同じ求積点で評価する** — 位相規約は
    exp(+jωt) / g = exp(-jkR)/R で farfield.c と共通、求積点は
    `cell_qpts()` (polygon.c) の 1 箇所から取る (セル形状の振り分けを二重に
    持たない)。電流セルの幅規格化は不変条件 4、電荷のサブセル重みは
    `pot_entry()` と同じ len/carea、鏡像規約は不変条件 8。`retardation = 0`
    では k = 0 (部分要素が静的なのに場だけ遅延させない)。地板面上で接線 E と
    法線 H が機械精度で 0 になることが鏡像符号の番人。平面波の全界
    (`nearpw.csv`) の入射界は右辺と同じ `pw_waves()` (mna.c) から組み、
    retardation に依らず k = ω/c。セルの寸法の `NF_NEAR` 倍より近い点は、静的な核を閉形式
    (`nf_line()` / `cell_field()`) にし、求積点では遅延の残りだけを足す。平面波の誘起電流・電荷は補償定理で
    ポート経路と突き合わせる。
    (`near loop Hz` / `near disk Ez` / `near vs far` / `near gp boundary` /
    `pw standing` / `loop shield` / `pw compensation` / `nearpw gp boundary` /
    `near close H (loop)` / `near close H (strip)` / `near close E (voltage)` / `near close E (curl)` /
    `near close H (retarded)`)
18. **混合モード S は単端 S の直交な組替えで作る** — `S_mm = M S Mᵀ`、M は
    差動対ごとに a_d = (a_p − a_n)/√2、a_c = (a_p + a_n)/√2 (対に入らない
    ポートは 1)。√2 を落とすと |S| が 2 倍、符号を落とすと d と c が入れ替わる。
    基準は差動 2·z0、同相 z0/2 で、対の z0 が等しいときだけ成り立つので
    入力検査で強制する。並びは d1..dP, c1..cP, 単端 (番号順)。
    (`mixed-mode (2 pairs)` / `mixed-mode Zref (2Z0,Z0/2)` /
    `twinline no conversion` / `twinline norm preserved`)
19. **散乱遠方界は送信と同じ放射ベクトルで作り、光学定理は回路と恒等的** —
    `farpw.csv` の散乱界は `segipw` (誘起電流) を `ff_nvec()` (far.csv と共通)
    に通すだけ。消光断面積 σ_e = −(4π/k) Im[ê·rE_s(d)/E₀] (exp(+jωt) 規約。
    e^{−iωt} の教科書式の複素共役で符号が逆) は、離散系では回路が受け取る電力
    ½ Re Σ emf conj(I) と恒等的に等しい。したがってエネルギー保存
    σ_e = σ_s + σ_a は誘起電流に放射の反作用がある retardation = 1 でだけ
    成り立つ (retardation = 0 では σ_e は吸収分のみ)。
    (`loop RCS sigma(y^)` / `loop sigma_ext (optical)` / `dipole scat energy` /
    `farpw compensation`)
20. **伝送線路は進行波の関係で組み、T = a e^{−jω td} の偏角が遅延** —
    端子電流 i1 / i2 (どちらも線路へ流れ込む向き) を未知数に足し、
    `v1 − Z0 i1 = T (v2 + Z0 i2)`、`v2 − Z0 i2 = T (v1 + Z0 i1)` の 2 行を
    スタンプする (mna.c)。Z / Y 行列の形は cot / csc を含み ω td = nπ で
    特異になるが、この形は対角が常に −Z0。exp(+jωt) 規約で e^{−jωtd} が遅延
    なので、符号を取り違えると反射が前進し S21 の位相が逆に回る。端子対ごとに
    電流は行き帰りで等しい (同相の経路を作らない) ので、容量性 PEEC の総電荷の
    保存 (3) を壊さず浮いた端子対で構造に繋げる。損失 dB は無ひずみ線路の
    片道減衰で、Z0 は実数のまま。`rlgc` の形 (R + Rs√f、G + ωC tanδ) は複素 Z0 と
    T = e^{−γ·長さ} を同じスタンプに入れるだけ (主値の平方根 Re ≥ 0 で受動側)。
    未知数ブロックは offS より前 (回路側) なので圧縮経路では前処理の Schur 補元に入る。
    (`tline Zin (lossless)` / `tline Zin (2 dB loss)` / `tline matched S (3 dB)` /
    `tline TDR delay` / `tline-fed dipole` / `tline compress = dense` /
    `tline rlgc Zin` / `tline rlgc vs ladder` / `tline rlgc = Z0/td`)
    表皮効果の内部リアクタンスは抵抗と同じ大きさ (Rs√f (1 + j)、`rlgc` の内部L = 1)。
    `coax` の導体は円筒の厳密解で、シールドは r = c で H = 0。Bessel 関数は指数を外した形で
    計算する (そのままだと高周波で溢れる)。
    (`tline coax Zin` / `tline coax low-f L` / `tline coax = rlgc (HF)` / `tline rlgc skin L` /
    `tline skin causality` / `tline coax guard`)
    多導体の `mtl` は同じ形の行列版 (Γ = √(Zs Yp)、Zc = Γ⁻¹ Zs、P = e^{−Γ·長さ})。固有ベクトルは
    使わない (均質な媒質で固有値が重なる)。Γ の平方根は −j Zs Yp に回してから取る。
    (`mtl S vs telegrapher` / `mtl even / odd modes` / `mtl matched Z = v L` /
    `mtl n=1 = tline (dipole)` / `mtl compress = dense` / `mtl parser guard`)
    断面の寸法 (`mtl_wire`、xsect.c) は円ごとの多重極展開で、境界条件は A + conj(L) = 0
    (共役を落とすと L も Rs もずれる)。Rs は ∮ js_i js_j dl で、基準導体の分も足す。
    (`mtl wire L (exact)` / `mtl wire Rs (Wheeler)` / `mtl 3 wires L (CSM)` / `mtl 3 wires Rs (CSM)` /
    `mtl 3 wires L C` / `mtl section = matrices` / `mtl section guard`)
    角線・箔 (`mtl_bar`) は辺ごとの境界要素。角の電荷密度は d^{-1/3} なので要素を角へ 5 乗で寄せ (強めると桁落ちで
    壊れる)、Rs の ∮ js² は要素内の分布の補正と、ns / ns/2 の 2 格子からの -5/3 次の補外で求める。
    (`mtl bar L R (exact)` / `mtl bar Rs (exact)` / `mtl bar strips (K/K')` / `mtl bar L C` / `mtl bar guard`)
    基板 (`mtl_sub`) は反射係数の等比級数の鏡像で C だけに効かせる (L と Rs は基板の無い断面)。係数の和は −1。層が複数か配線が層の中
    なら、界面の分極電荷も未知数にする (`lay_cap()`。C は自由電荷 = 接する媒質の ε × 全電荷から)。界面の要素は配線の角までの距離で決める (面までの距離に合わせると未知数が幅/隙間に比例)。
    (`microstrip C (spectral)` / `microstrip loss weight` / `microstrip er = air er` / `microstrip layers` / `microstrip thin mask` / `microstrip guard`)
    絶縁被覆 (`mtl_coat`) は多重極の半径を被覆の外半径に取り、反射係数 Γ_k を掛ける。C だけに
    効かせ、L と Rs は裸の断面で解く。
    (`mtl coat coax C and G` / `mtl coat limits` / `mtl coat C (CSM)` / `mtl coat G (CSM)` /
    `mtl coat = tline tanD` / `mtl coat guard`)
    `mtl_skin = 1` は反射係数を円柱の渦電流の Γ_k(f) = I_{k+1}/I_{k−1} に替え、Zs = jω μ0/2π P(f) +
    孤立した円柱の内部インピーダンスとする (R + Rs√f は足さない)。地板は半無限の導体とし、鏡像の項 1/D^n と
    ln D に Carson 型の積分を足す (空間の複素数と時間の複素数は別なので、時間の実部・虚部で係数行列を分ける)。
    角線 (`mtl_bar`) は断面を矩形のセルに分けた体積フィラメント (`bs_zs()`)。表皮深さの等倍まで寄せた格子とその 2 等分の
    2 次の補外で求め、係数行列は複素対称なのでピボット無しの LDLᵀ (行ごとに独立な並列化) で解く。
    (`bar skin low freq R L` / `bar skin = filaments` / `bar skin plane = slab` / `mtl bar plane = slab` / `bar skin spice S`)
    ∬∬ ln r の閉形式は小さいセルと大きいセルの対で桁落ちするので、丸めの見積りが 1e-8 を超えたら小さい方を求積する。分割や補間の
    数に黙って効く上限を置かない (箔の R が 45 % 小さく出た)。未知数が `XS_MAXU` を超えたら理由を言って止める。
    (`bar skin mirror pair` / `bar skin wide foil` / `bar skin HF limit` / `mtl bar size guard`)
    (`mtl skin Zs (ODE)` / `mtl skin = tline coax` / `mtl skin dc limit` / `mtl skin HF limit` / `mtl skin guard`)
    損失のある線路の SPICE 出力 (`spice = 1 kmin 分割数`) は [Y/2] 線路h/2 [Z] 線路h/2 [Y] ... の対称な並び
    (2 次)。線路の側の C は f → ∞ の値、√s は R‖L、分散は R–C の対数間隔の和で、素子は正。
    厳密な内部インピーダンス (`mtl_skin = 1` / `coax`) は Zs − jωL だけを RL 分枝に当てはめる (L は線路の側)。
    (`lossy line spice S` / `exact line spice S` / `mtl spice guard` / `mtl shield leakage Zt`)
    `tline_diel` / `mtl_diel` は C(f) = C + Cd h(f)、h(f0) = −j (Cd = C tanδ、被覆込みなら材料ごとの重み付き)。
    損失だけでなく C の実部も動かす (片方だけだと因果的でない)。
    (`tline diel Zin (Debye)` / `mtl diel with coats` / `tline diel causality` / `line diel guard`)
21. **励振の重みはポート解の重ね合わせ、Pin は wᴴZw** — `excitation` の重み
    w_j で電流 (`segi`) と**電荷 (`cellq`) の両方**を重ね合わせる (output.c の
    `exc_mix()`。近傍界の −∇φ は電荷から来る)。入力電力は相互結合を含む
    Pin = ½Re(Σ conj(w_i) Z_ij w_j) (`exc_pin()`)。行が無ければ base をそのまま
    返して従来とビット一致。重みの位相は e^{+j 位相} (電源と同じ規約)。
    (`array antiphase null` / `array near Ez (x=0)` / `array Pin = Re(wHZw)/2` /
    `array ff eff (antiphase)` / `array ff eff (in-phase)` /
    `excitation superposition` / `excitation default`)
22. **区分線形の電流基底 (basis = 1) は電荷で駆動する傾斜関数** — J = Σ I_k p_k +
    Σ c_n χ_n、c_n = jω q_n、χ_n は節点 n の電荷セルの半区間上の (L_h − s) ô_h/L_n
    (ô_h は節点から外向き、節点側の端は seg_t の `nend`)。χ_n で試験すると
    <χ_n, −∇φ> = φ(節点) − φ̄_n なので節点電位は点電位で、電荷行に
    jω(Kᵀ I + X c)、KVL 行に + ω² K q を足す (電荷を陽な未知数にする並びが必須)。
    平面波の右辺 (電荷行に + <χ_n, E_inc>) と遠方界 (c_n χ_n の放射) も同じ関数で
    足さないと送受の相反が崩れる。ω → 0 で従来に戻り、basis = 0 はビット一致。
    (`basis1 = study (4/arm)` / `basis1 coarse accuracy` / `basis1 ff efficiency` /
    `basis1 monopole = dip/2` / `basis1 2-port symmetry` / `basis1 low-f = basis0` /
    basis 系の `recip`)
23. **SPICE 出力 (spice = 1) は f = 0 の部分要素を solve() の前に書く** — 遅延ありでは
    solve() が Lp / C を周波数ごとに作り直すので、main の静的な充填の直後に書く。
    セルは n1 —R— X_k —L— n2 (誘電体は R の代わりに C_e)、L の dot は n1 側、
    K = Lp_kl/√(Lp_kk Lp_ll) は逆向きで負。容量は Maxwell の行列を節点 - 基準
    (行和) と節点間 (−C_ij) に分け、負の枝も省かない (`capacitor` は負を受け付ける)。
    数値は %.16e。読み戻しは元の PEEC と丸めの差だけで一致する。
    (`spice reimport (mixed)` / `spice reimport (gp 4-port)` / `spice reimport (diel)` /
    `spice netlist integrity` / `spice kmin threshold`)
    無損失の `mtl` はモードごとの T と E / F (V = Tv Vm、Im = Tvᵀ I、対角化は Kᵀ L K の対称固有値問題)。
    (`mtl spice S (netlist)` / `mtl spice S (homog.)` / `mtl spice modal delay` / `mtl spice guard`)
24. **S パラメータ素子 (sparam) は電力波の b = S a を 1 ポート 1 行で組む** —
    ポート電流 I_i (n_i+ から素子へ流れ込む向き = tline の端子電流と同じ) を
    未知数 (offB、offS より前の回路側) に足し、
    `V_i − Zr_i I_i − Σ_j S_ij √(Zr_i/Zr_j)(V_j + Zr_j I_j) = 0` をスタンプする
    (mna.c)。Z / Y を経由しないので I − S が特異 (半波長線路・開放) でも有界。
    S = [[0, T], [T, 0]]、Zr = Z0 で tline の 2 行と同じ係数になる (結果がビット一致)。
    √(Zr_i/Zr_j) は実の基準抵抗が異なるポート間の電力波の換算で、落とすと
    基準抵抗が混在するファイルが静かにずれる。1.1 の 2 ポートだけ列順が
    11 21 12 22 (2.0 は `[Two-Port Data Order]` に従う)。掃引周波数の S は隣接
    2 点の線形補間で、範囲外は入力検査で拒否 (外挿しない)。Y / Z のファイルは
    `V_i − Σ Z_ij I_j = 0` / `Σ Y_ij V_j − I_i = 0` をそのまま組み、1.1 は R で
    規格化された値 (Z = zR、Y = y/R)、2.0 は規格化しない値。`[Matrix Format]`
    Lower / Upper は三角を対称に埋める。
    (`sparam line Zin` / `sparam 1.1 2-port RI` / `sparam 2.0 3-port DB` /
    `sparam interpolation` / `sparam = tline (dipole)` / `sparam compress = dense` /
    `sparam parser guard` / `sparam Z 1.1 (R 50)` / `sparam Y 2.0 Upper` /
    `sparam Z normalization`)
    2 ポートの H / G も行ごとにそのまま組む (1.1 の規格化は 11 と 22 だけで、H と G で逆)。混合モード
    (`[Mixed-Mode Order]`) は読み込み時に単端へ戻す : S は直交行列、Z は電流の変換、Y は電圧の変換。
    (`sparam H 1.x` / `sparam G 2.x` / `sparam mixed-mode S` / `sparam mixed-mode Z` / `sparam H/G/mixed guard`)
25. **受動性は S の最大特異値、Jacobi 法の固有値で求める (passivity = 1)** —
    σ_max² は A = SᴴS (エルミート半正定値) の最大固有値 (`sym_eig()`)。べき乗法は上位 2 つの
    特異値が近いと収束せず、小さい側に外れて能動な S を受動と報告する (実際に踏んだ)。
    判定は σ_max ≤ 1 + 1e-9。
    最大の |S_ij| や対角の |S_ii| で代用すると非相反・非対称な S で過小評価する
    (2x2 の閉形式 σ² = (T + √(T² − 4|det S|²))/2 との比較が番人)。後処理なので
    Zin や S は変わらない。
    (`passivity 3dB line` / `passivity lossless` / `passivity amplifier` /
    `passivity 2x2 closed` / `passivity close sigma` / `passivity PEEC 4-port`)
26. **vectfit の基底は実の留数を持つ形、共役対の留数は c1 ± j c2 (vectfit)** —
    共役対 a, a* の基底は φ1 = 1/(s−a) + 1/(s−a*)、φ2 = j/(s−a) − j/(s−a*) で、
    極の同定の行列は A = [[α, β], [−β, α]]、b = [2, 0] (この組でないと σ の零点が
    ずれる)。s は ω_max で規格化して解き、出力で a·ω0、r·ω0、e/ω0 に戻す。
    S には e を付けない (S は有界)。後処理なので Zin や S は変わらない。
    (`vectfit pi S` / `vectfit pi Y` / `vectfit RLC S real` / `vectfit RLC Z` /
    `vectfit PEEC poles` / `vectfit PEEC rms`)
    `vfspice = 1` の枝は端子間が −Y_ij、対基準が Σ_j Y_ij (符号か行和を落とすと
    多ポートだけ狂う)。`vfit.cir` は独立な節点解析で掃引値と比べる。
    (`vfspice RLC elements` / `vfspice pi elements` / `vfspice retarded dipole` /
    `vfspice 4-port`)
    `vfpassive` は Re Y の対称部の最小固有値を、掃引点ではなく Hamiltonian 行列の
    虚軸固有値と全部の極の周辺で区切った区間ごとに調べる。弱減衰の極では虚軸固有値が
    丸め誤差に埋もれるので、極の周辺の区切りを外すと鋭い違反を見逃す。受動化では
    留数を対称化する (検査は対称部で行うため)。
    `vfweight = 1` は極の同定と留数の同定の**両方**の行に 1/|H| を掛ける (片方だけだと相対誤差が残る)。
    (`vfweight relative` / `vfweight exact poles` / `vfweight passive` / `vfweight default/guard`)
    (`vfpassive worst 1-port` / `vfpassive worst 2-port` / `vfpassive 4-port` /
    `vfpassive 4-port Zin` / `vfpassive default/guard`)
    S のモデルでは 1 − 最大特異値を同じ手順で調べる (要素の絶対値では見逃す)。制約は
    Re(uᴴSv) <= 1 で、S は非相反でもよく、対称化は掃引した S が相反なときだけ行う。
    残りはモデル全体の縮小で消す。
    (`vfpassive S worst 1-port` / `vfpassive S worst 2-port` / `vfpassive S non-recip.` /
    `vfpassive S 4-port` / `vfpassive S lossless`)
    Z の条件は Y と同じ (Re Z と s の係数 e が半正定値)。e は留数と一緒に二次計画で動かす
    (一様な L / C で持ち上げるだけだと帯域内の変化が桁違いに大きい)。極の |Re| には下限を
    付ける (Z の直列コンデンサの極は s = 0 で、w = 0 の評価が 0 除算になり得る)。
    (`vfpassive Z worst 1-port` / `vfpassive Z worst 2-port` / `vfpassive Z negative L` /
    `vfpassive Z dipole` / `vfpassive Z 4-port` / `vfpassive Z RLC/guard`)
    `vftran` は区分線形の励振の応答を ∫e^{a(t−τ)}τdτ = t²φ2(at) の重ね合わせで閉形式に
    計算する。共役対の寄与は 2Re(r·R)、つまり c1 に 2Re R、c2 に −2Im R。時間は ω0·t、
    s e の項は x'(t)/ω0 (規格化の戻し忘れは S では見えず Z / Y でだけ狂う)。
    (`vftran RLC Q=100 Y` / `vftran R-L-RC Z pulse` / `vftran pi S` / `vftran PEEC dipole` /
    `vftran default/guard`)。折れ線の表 (`table`) と `repeat` は、極ごとの状態を区切りごとに e^{ah} と φ1・φ2 で
    厳密に進める (`wave_advance()`、計算量は (区切り + 標本) × 極) (`vftran table RLC` / `vftran clock` / `vftran table sine`)
    `vectfit = N V` (平面波の誘起電圧) は当てはめの前に e^{−jωτ} を掛ける (τ = `pw_advance()`、
    波面が導体に最初に届く時刻を t = 0 にする)。原点より波源側の導体は原点基準だと t < 0 に
    応答が始まり、安定な極では表せない。
    (`vfit V loop (d/dt)` / `vfit V resonant loop` / `vfit V translation` /
    `vfit V PEEC dipole` / `vfit V guard`)
27. **曲面の誘電体は全電荷で組み、電束は立体角で書く (dball / drod)** — 導体の電荷は囲む媒質の ε で割って P に
    掛ける。パネルを貫く電束は立体角の閉形式 (自分自身は 0) なので束縛電荷の総和が分割によらない。損失・分散が
    あれば周波数ごとに P' を作り直す。(`dball inside (series)` / `dball outside (series)` / `dball loss (series)` /
    `dball nested (exact)` / `dball over gp = mirror` / `drod in coax (exact)` / `drod tube in coax` / `dball spice S` / `dball guard`)
    平面波では分極が導体に作る電位 φ を右辺に入れ、電荷は q = C (V − φ) で取り出す (片方だけだと全界が静かにずれる)。
    (`dball near E (Gauss)` / `dball in plane wave E` / `dball Voc 3/(e+2)` / `dball far field 3/(e+2)` /
    `dball Rayleigh scatter` / `dball gp E tang = 0` / `dball gp near = mirror` / `dball floating wire q = 0` /
    `dball compression = dense` / `dball basis = dense` / `dball + brick coupling` / `dball parallel planes`)
    面の上の点の立体角は ±2π の符号が丸めで決まるので、点を外へわずかに動かす (`off_surface()`、鏡像の点も)。囲む媒質は
    電荷セルの求積点ごとに電束と同じ多面体で決め (セルに 1 つだと、面をまたぐセルでガウスの法則が破れる)、元の形と
    食い違う点は `to_side()` で元の形の側へ動かす。逆に物体の親と重なりはパネルの中心ではなく
    元の形で決め (`body_rel()` / `brick_overlap()`)、多面体どうしの交差は `mesh_cross()` で拒否する。
    (`drod flush electrodes` / `drod surface wire (Gauss)` / `drod on gp far = mirror` / `dball thin coat = core` / `dball exact overlap` /
    `drod filled coax` / `drod embedded wire`)
28. **磁性体の ΔLp はエネルギーの形 (F^T M⁻¹ F) と厳密な循環で組む (mball / mrod)** — 源の界を H_j = ∇g_j + c_j h と分け、
    ΔLp_ij = μ0 [g_iᵀ (N/χ + V)⁻¹ g_j + Σ χ Q c_i c_j]。V = 単層、N = 内部の Neumann → Dirichlet = P S⁻¹ Pᵀ、S = W + Bᵀ V⁻¹ B (Galerkin 法)。
    V と S を Cholesky 分解して使うので、分割の粗さや求積の誤差によらず ΔL'・ΔL'' とも対称で半正定値 (受動)。重心の選点と
    (FᵀΓ + ΓᵀF)/2 の対称化では、粗い細長い棒で負の抵抗が出る (実際に踏んだ)。1/χ は物体ごとに実部も虚部も 0 以上、χ の虚部は −μ' tanδ
    ((μ' − 1) ではない)。磁荷の総和は物体ごとに 0。磁性体の mrod の軸・端面の分割は縁に寄せる (`rod_pos()`、誘電体は等間隔のまま)。
    c は枝ごとの Gauss の積分 (立体角) を節点から節点までの折れ線で取り、閉じた回路の和を厳密に整数にする
    (μr が大きいほど ΔLp はこの項で決まる)。端の開いた枝では rot H ≠ 0 なので、c は芯の断面で平均し、h と直交する残りは捨てる。
    ΔLp は lp_fill の後に 1 回だけ足す (`main.c`)。透磁率の分散 (`msurf_disp()`) があれば V・N・g・c を 1 回だけ作って `p->msf` に持ち、
    `solve()` が周波数ごとに `msurf_freq()` で p->lp = 磁性体なしの Lp + ΔLp(f) に置き換える (足し込まない)。材料が 1 種類なら三重対角、
    2 種類以上なら LU。μ' < 1 では M の実部は正定値と限らないが Im(1/χ) ≥ 0 なので ΔL'' ≥ 0 は保たれる。
    (`mball loops (series)` / `mball loss (series)` / `mball two bodies` / `mrod solid (Bessel)` / `mrod toroid (exact)` /
    `mrod N turns, 2 windings` / `mrod linked cores` / `mrod open wire` / `mball bar/plate/quad` / `mrod subdivided turn` /
    `mball two, one dispersive` / `mball dispersion (series)` / `ferrite cores (exact)` / `ferrite table (exact)` / `mrod two solvers` / `mrod passive (mu' < 0)` /
    `mrod passive (coarse)` / `mrod short, high mu` / `mrod thin disc` / `mball spice reimport` / `mball noop / threads` / `mball guard`)。場の計算 (`msurf_field()`) は符号の約束に注意 : 荷重 r = ∫curlφ・A なので
    磁荷は −t、表面電流 M×n は +ψ_a curlφ_a + χ c h×n (c は軸の向きの電流で正)。平面波の荷重と放射ベクトルは同じ求積・同じ位相で組む (相反)
    (`mball plane wave (dipole)` / `mrod reciprocity` / `mrod toroid field` / `mball field noop`)。
    地板の鏡像は磁性体の外側の量 (V・r・c と場) だけに足し、S と N には入れない。磁荷の鏡像はどれも同じ符号 (|gp_sign|)、表面電流は gp_sign と gp_vec
    (`mball ground (series)` / `mrod ground = mirror`)。誘電体とは準静的では独立 (ΔLp は Lp、束縛電荷は電位係数)
    (`ball eps + mu (dipoles)` / `mrod brick through core` / `mball + dball netlist`)。
    多角形の押し出し (`mprism`) は窓ごとに循環 c_k を持ち、ΔLp に χ Σ Q_kl c_k c_l が入る (`prism_harm()`。c は磁束関数の等高線、場の面電流は磁位 θ から)。分割した面が元の形そのものなので、接触・包含・重なりは分割した面で決める
    (`mprism closed cores` / `mprism C / E cores` / `mprism cube (literature)` / `mprism narrow gaps`)
    芯の中の B (`corefield`、`msurf_b()`) は等価な表面電流の界で求める。B = μ0 μr H は開いた芯の H の誤差を μr 倍にする
    (E 形の芯で損失が 50 倍)。(`corefield loss vs port R` / `corefield closed form` / `corefield default/guard`)
    `steinmetz` の B は波高値で、1 周期の |B(t)| の最大値 √((Σ|B|² + |B·B|)/2)。√Σ|B|² は磁界が回る所で √2 倍まで大きい。
    `corewave` (iGSE、igse.c) は正弦波で `steinmetz` に戻る ki と peak-to-peak の ΔB を使い、マイナーループを分ける。巻線ごとの B の符号を落とさない。
    (`corefield Steinmetz` / `corefield iGSE`)
    `dcbias` (sat.c) の動作点は割線の μ、交流は微分透磁率 μ_inc で解く。χ(f) は虚部も同じ比で縮める。|H| の実効値は ∫|H|² dV = τ·Nτ/χ² + ΣQcc を体積で割る。
    物体ごとに μ が変わるので、同じ材料でも 1 材料の三重対角の経路は使わない。(`dcbias closed form` / `dcbias coupled/guard`)
    `dcsweep` は動作点を変えるたびに `msurf_reset()` で Lp を作り直し、最後に `dcbias` の点へ戻す。(`dcsweep vs dcbias` / `dcsweep guard`)
    λ とエネルギーは割線の μ から求め、λ = ∫L dI、W = ∫Σ I dλ を保つ。(`dcsweep flux vs L`)
    `dcspice` の `li.cir` は I = 0 で磁束 0 を基準にし、表の点を厳密に通す。(`dcspice vs li.csv`)
    `dcfield` は割線の μ での磁化から求める (near.csv は微分透磁率)。`satcells` の芯の中は要素の B を使う。(`dcfield sphere (exact)` / `dcfield vs near`)
    `satcells` (satv.c) は三角柱の要素の発散の無い 4 関数と面の磁位で解く。Newton 法の Hessian = 小信号の行列なので、χ のテンソル (沿う向き χi、直交 χs) を両方に使う。
    面の行列 V は層の差だけで決まる組を写して使い回す (地板の鏡像の分は写さない)。複素の行列は、どの物体も Re c > 0 なら軸交換なしの複素対称分解、そうでなければ LU。
    まわりの場は面の磁荷 (H) と M × n (E)、遠方界は ∫ψM dV。平面波の荷重と遠方界は同じ「要素の中で位相は一定」の近似にそろえる (相反性)。磁化の鏡像には電流の符号を掛けない。
    (`satcells closed form` / `satcells vs vie_core` / `satcells energy/image` / `satcells field vs surface` / `satcells field EMF` / `satcells reciprocity`)

## メモリ

**`peec_t` に動的配列メンバを足したら `peec_free()` (src/input_data.c) にも足す。**
忘れると CI の `sanitize` ジョブが落ちる。密行列 (`lp` / `cmat`) が規模に比例して
増えるので実用上も効く。

## 並列化とスレッド数不変性

OpenMP で並列化しているのは `lp_fill` (partial.c)、`pot_fill` (potential.c)、
`lu_decomp` の残余行列更新 (lu.c)、GMRES の行列ベクトル積 (iterative.c)、
H 行列のブロック充填と matvec (hmatrix.c)、前処理の葉 LU (precond.c)、
近傍界と芯の中の B の観測点ループ (nearfield.c)、角線の断面 (`mtl_bar` + `mtl_skin`、xsect.c)、誘電体の表面パネル (dsurf.c)、磁性体の表面 (msurf.c) と体積要素 (satv.c) の 11 箇所。**いずれも要素・行・ブロックごとに独立で、順序依存の加算
(リダクション) を持たない** (GMRES の内積・Gram-Schmidt は直列。H 行列の
matvec は葉行クラスタ = 出力の互いに素な区間ごとに並列化する。ブロックの
行区間は木の階層をまたいで重なるので、行クラスタ単位の並列化は競合する —
実際に踏んだ)。スレッド数を変えても結果はビット単位で一致する。

- 並列ループ内で共有配列に `+=` しない (`pot_fill` は一時配列に出してから直列で集約)。
- `peec_check.sh` が `-n 1` と `-n 4` の `zin.csv` / `near.csv` / `nearpw.csv` 完全一致を
  判定している。
  リダクションを持つ並列化を足すとここが落ちる。その場合は「一致する」という
  README の主張ごと見直すこと。
- 疎行列 LU (sparse.c、前処理の Schur 補元) は**全体が直列**。GMRES の前処理
  として固定の順序で呼ばれるだけなので、スレッド数不変性の心配が無い。

## 入力キーを足すとき

- パースは `src/input_data.c` の `else if` 連鎖の末尾に足す。
- **既定値は「キー省略時に従来動作と完全一致」**にする (後方互換)。
  `memset(p, 0, sizeof(peec_t))` の後に既定値を代入する。
- 未知のキーは無視する (前方互換)。末尾に足すだけでこの性質は保たれる。
- **数値は `num()` / `inum()` / `count()` で読む** (`atof` / `atoi` は使わない)。語全体が
  有限の数でなければキーと語を表示して err を立てる。個数は上限 (`MAXCOUNT`) 付きだが、
  積は int をあふれるので double で数えて `MAXCELL` と比べる。スイッチは `inum()` に
  許す値の範囲を渡す。番人は `input bad values` (不正な行を 1 行足せば判定に入る)。
- README の入力キー表に 1 行足す。

## 検証ケースを足すとき (新機能には必須)

1. `data/sample/<name>.peec` を作り、**先頭コメントに解析解の導出を書く** —
   使った公式、代入した数値、期待値、許容誤差の根拠。後から検算できることが目的。
2. `data/sample/peec_check.sh` に判定を足す。`chk <label> <actual> <expected> <tol>`
   を使い、値は `zin.csv` か `peec.log` から awk で取る。
   ヘルパ : `getL` (= Xin/2πf)、`getR` (= Rin)、`getC` (= 総容量)、`getS` (= S 成分)。
3. **期待値はコードとは独立な出所にする**。教科書の公式、文献値、または別経路の
   実装との相互検証。コード自身の出力を期待値にすると回帰テストにしかならない。
4. スクリプトは POSIX sh + awk/grep/sed のみ。CI は Windows でも同じスクリプトを
   Git Bash (`shell: bash`) で走らせる。
   **`$( … )` の中に `case … 値) …` を書かない** : macOS の sh は bash 3.2 で、パターンの
   `)` を置換の終わりと誤読する (実際に踏んだ : Linux / Windows では通る)。
5. **awk は実装差に注意 (CI は gawk、ローカルは mawk のことがある)**。gawk は
   0 除算で停止し、mawk は inf / NaN を黙って返す。NaN は `if (e > mx) mx = e`
   の最大値から**黙って抜け落ちる**ので、その点の比較が無かったことになる
   (実際に踏んだ : tan の発散する θ = π/2 の行がローカルでは比較されず、CI では
   停止した)。期待値の式は発散点の無い形 (tan より sin/cos、tanh より
   cosh/sinh) で書き、誤差の最大値は `if (!(e <= mx)) mx = e` と書いて NaN を
   判定の失敗に変える。点数 (`n == 5` など) も必ず確かめる。
   **未代入の変数・配列要素を関数の引数に渡さない** : mawk は 0 として扱うが、
   gawk 5.2.1 は内部エラーで停止するか NaN を返す (実際に踏んだ)。push 前に gawk でも
   流すと確実 (`awk` という名前で gawk を PATH の先頭に置く)。
6. **走っている `peec_check.sh` を編集しない**。sh はスクリプトを逐次読みするので、
   実行中 (sanitize ビルドだと 1 時間近くかかる) に行を足すと読み位置がずれ、
   無関係な行で構文エラーや不可解なコマンド (実際に踏んだ : `cp: invalid option
   -- '8'`) になって止まる。長い検証は写しを `data/sample/` に置いて走らせる
   (`SRC` はスクリプトの場所から決まる) か、編集を終えてから走らせる。

許容誤差の目安 :

| 種類 | 目安 |
|---|---|
| 解析式を厳密に再現するはずのもの | 0.1% |
| 近似式・級数展開との比較 | 0.5% |
| 漸近極限との比較 (補正項が残る) | 1% |
| 低次基底の離散化誤差を含むもの | 2〜10% |

許容を緩めるときは、なぜ緩いのかを .peec のコメントに書く。

## 多ポート解析

`port` を複数書くと Z 行列 (ポート j に 1A 注入、他ポート開放) と S 行列
(電力波の定義、`solve.c` の `z_to_s()`) を求め、`peec.log` の表と Touchstone
`peec.sNp` に出力する。基準抵抗はポートごとに指定できるが、Touchstone 1.1 は
1 個しか記録できないので port#1 の値を書いて注記する。`touchstone = 2` で
Touchstone 2.0 の `peec.ts` も書き、全ポートの基準抵抗を `[Reference]` に記録する
(`output_touchstone2()`、データは行優先で 2 ポートは `[Two-Port Data Order] 12_21`)。
**2 ポートだけ Touchstone の列順が S11 S21 S12 S22 と転置になる** (仕様)。

`mixedmode = p1 n1 [p2 n2 ...]` で混合モード S_mm = M S Mᵀ (差動 / 同相) を
`mixed.csv` と `peec.log` に出す (`output_mixed()`)。対の 2 ポートの z0 は
等しいこと (差動 2·z0 / 同相 z0/2 の基準はその場合だけ定義できる)。

## CI

`.github/workflows/ci.yml` の 4 ジョブ :

| ジョブ | 内容 |
|---|---|
| `build-linux` / `build-macos` / `build-windows` | ビルド + `peec_check.sh` (全 OS 同一スクリプト) |
| `sanitize` (Linux) | ASan + UBSan + LeakSanitizer で同じ検証を実行 |

タグ `v*` push で Release にバイナリを添付する。

## 既知の制限

- 厚み方向の電流分布 (体積セル) は `plate` の `分割数t` と `bar` の
  `分割数w 分割数t` (断面分割) で対応済み。ただし Hoer–Love 閉形式が使えるのは
  軸・断面がそろった平行バー対のみで、それ以外 (遠方・非平行) は中立面リボンの
  面積分に落ちる。丸線 (`wire`) は `断面分割数` で断面を等面積の階段近似に
  分割できる (収束は O(セル幅)、n = 10 で抵抗の増分 −2〜3%)。分割しない丸線の
  表皮効果は Bessel の内部インピーダンス (近接効果は扱わない)。層間・断面内は各ノードで並列接続
  (共有ノード、VFI 近似) であり、厚み方向・断面内の横方向の伝導は陽には解かない。
- 面導体は平面パネル (矩形 `plate` / 凸四辺形 `quad` / 円板 `disk`) のみ。
  3 次元曲面 (円筒など) は平面パネルのファセット化で近似する。
  `quad` / `disk` の厚み方向分割 (`分割数t`) は層を厚みのない多角形の面積分で
  結合する (plate の層は Hoer–Love) ので少ない層数での誤差が大きい。パネルの
  DC 抵抗は格子の双対幅で決まり、矩形格子では厳密、歪んだ格子・極格子
  では O(格子幅²) の系統誤差を含む (弦近似)。
- 既定 (basis = 0) は電流が区間ごと一定、電荷がセルごと一定の低次基底。共振近傍の
  精度は分割数依存 (互い違い格子で Rin は 2 次以上の収束)。`basis = 1` は細線の
  電流を連続な区分線形にする高次基底 (節点電荷で駆動する傾斜関数の Galerkin、
  basis.c) で、粗い格子で正確 (Rin 誤差が片腕 4 分割で 1/3、8 分割で 1/2) だが、
  電荷が区分一定のままなので漸近的には 1 次程度で従来より遅い (電荷も高次に
  すると節点電位 = セル平均の回路解釈が成り立たない)。面導体・体積セル・誘電体・
  圧縮とは併用不可 (近傍界は傾斜関数の電流も電荷サブセルの求積点で積分する)。独立実装の `tools/basis_study.py` で検討を再現できる。
  Xin はデルタギャップのギャップ容量で対数的に増えるので収束判定に使わない。
- 地板 (`groundplane`) は無限 PEC 面で 3 枚まで (軸に垂直、または `normal nx ny nz d` の斜めの面。
  面どうしの角度は 180/n 度。平行な 2 面は 1 組、垂直な導体は retardation = 1 のみ)。積分回数は 2^面数 倍になるが未知数は
  増えない。導体は各面の + 側に置く (はみ出しはエラー)。x / y 面の遠方界は
  面の手前の半空間を φ の台形則 (面上は重み 1/2) で積分するので、φ 分割数は
  4 の倍数にして面上を格子点に載せる。
- 曲面の誘電体 (`dball` / `drod`) は準静的で、遅延と併用できず、ブリックと重ねられない。近傍界の H は導体の電流の分だけ。
- 磁性体 (`mball` / `mrod` / `mprism`) は線形・準静的。μr は一定か Debye / Lorentz 極 (drude / sigma は拒否) か表 (`table`、log f の線形補間、外挿は拒否)。導体・ほかの物体と接触できず、誘電体ブリックとは接するのはよいが重ねられない (dball / drod は重ねてよい)。遅延・圧縮・basis とは
  併用できない。SPICE は tanδμ = 0 かつ分散なしだけ。芯の中を通る変位電流は入らない。
- 分散のあるブリックの過剰容量は SPICE では R / L / C の枝で厳密に書く (`src/spice.c` の `sp_excess()`、`spice reimport (disp.)`)。
  分散の無い tanδ は因果的でないので拒否する。
- 誘電体 (`dielectric`) の単位は直交直方体。ほかの形は格子を揃えたブリックを並べる (`dielectric dC (L shape)` /
  `dielectric split = one`)。損失は一定 tanδ または多極分散
  (Debye 極 `f de`、Lorentz 極 `lorentz f0 de g`、導電性の Drude 項
  `drude fp g` と導電率 `sigma s` の任意の組合せ) のどちらか (併用は損失の
  二重計上なので入力検証で拒否)。Drude と導電率は直流で発散するので直流極限の
  和 ε∞ + ΣΔε = εr には入れない (枝のアドミタンスは直流で σA/len に収まる)。
- 面格子の縁寄せは `grading = 1` (plate/quad 余弦・disk 正弦)。plate の
  メッシュ生成は非一様間隔対応 : 幅・中心・電荷セルは格子座標配列の
  隣接中点 (双対区間) から導く。等間隔時の式は従来と同一で省略時は
  完全後方互換。`node =` で格子点に繋ぐ入力は縁寄せ後の座標に置くこと
  (座標がずれると nodetol マージが外れて接続が切れる)。
  節点の束縛電荷は a–b 面内の双対矩形パネルで表す近似 (表面電荷が a–b 面に
  支配的な配置 — 基板・平行平板 — で正確)。`capacitance = 1` 必須。
- 遠方界 (`farfield`) の `far.csv` は port #1 の 1 A 励振、または `excitation` の
  電流励振の重ね合わせ (Pin は相互結合込みの Re(wᴴZw)/2) に対する値。効率が意味を持つのは
  `retardation = 1` のとき (準静的電流は放射を含まない)。平面波併用時の
  `farpw.csv` は誘起電流の散乱界と RCS。光学定理の消光断面積は地板なしのときのみ。
- 近傍界 (`nearfield`) の `near.csv` は port #1 の 1 A 励振 (または `excitation`)、`nearpw.csv` は
  平面波入射時の全界 (入射 + 反射 + 散乱)。入射界は `retardation` に依らず
  k = ω/c で評価する。観測点はセル寸法
  程度以上離すこと (セル上の積分は数点の求積)。`capacitance = 0` では電荷が
  無いので E は −jωA の項だけ、`retardation = 0` では部分要素と揃えて
  静的 (k = 0) に評価する。
- 平面波 (`planewave`) は 1 行が 1 波。複数行 (PW_MAX = 8 行まで) は同時入射の
  重ね合わせ (起電力・入射界・散乱界とも)。leff / RCS は 1 行目の振幅で規格化、
  光学定理の消光断面積は単一波・地板なしのときだけ。`pw.csv` はポート間に素子が
  無いときだけ Voc として読める。
- 過渡応答 (`transient`) は掃引の逆フーリエ変換なので、応答が `1/Δf` 以内に
  減衰しないと巻き込み (時間領域エイリアス) が起きる。Q の高い共振では
  分割数を増やす。時間分解の下限は Δt = 1/(2f_max) で、既定の −40 dB では
  ガウス幅が σ ≈ Δt (帯域を使い切った状態) になる。
- 面セル・多角形セルの静的部は外側求積の次数を距離で落としている
  (`ribbon_nq()` / `POLY_R7`、不変条件 13)。充填が平板で 3.1 倍・パネルで
  1.5 倍速くなり、Zin の変化は 1e-8 以下。次数を落としてよいのは静的部だけで、
  自己項・隣接項は最高次を使う。
- 行列は密。O(N²+M²) の積分と O((N+M)³) の LU (LU は並列化済みだがオーダーは不変)。
  実測では未知数 ~7500 までは充填が支配的で、それを超えると LU が追い越す。
  `acceleration = 1` で掃引の LU 回数を減らせる (前処理 GMRES、密 LU と実質同一の
  結果、収束しなければ自動で LU に戻る)。fill の O(N²) と行列の密メモリは不変
  (ACA 圧縮が次の段階)。
