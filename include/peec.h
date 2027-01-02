/*
peec.h

OpenPEEC : 準静的 PEEC (部分要素等価回路) 回路ソルバー
定数・構造体・全プロトタイプ
*/

#ifndef _PEEC_H_
#define _PEEC_H_

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "complex.h"

#define PROGRAM "OpenPEEC"
#define VERSION_MAJOR 1
#define VERSION_MINOR 0
#define VERSION_BUILD 0

#define FN_LOG "peec.log"
#define FN_CSV "zin.csv"
#define FN_DIST "dist.csv"
#define FN_FAR "far.csv"
#define FN_PW "pw.csv"
#define FN_TRAN "tran.csv"
#define FN_NEAR "near.csv"
#define FN_NEARPW "nearpw.csv"
#define FN_CORE "core.csv"
#define FN_SAT  "sat.csv"
#define FN_LI   "li.csv"
#define FN_LICIR "li.cir"
#define FN_BDC  "bdc.csv"
#define FN_MM "mixed.csv"
#define FN_FARPW "farpw.csv"
#define FN_CIR "peec.cir"
#define FN_TS2 "peec.ts"
#define FN_PASS "passivity.csv"
#define FN_VF   "vfit.csv"
#define FN_VFCIR "vfit.cir"
#define FN_VFTRAN "vftran.csv"
#define VF_MAXPOLE 200               // vectfit の極の数の上限
#define PW_MAX 8                  // planewave の行 (同時入射の波) の上限
#define PW_WMAX (GP_MAXGRP * PW_MAX)    // 地板 (3 面まで) の反射波を含む波の数の上限

// 数学・物理定数 (自前マクロ : <math.h> の M_PI には依存しない)
#define PI   (4.0 * atan(1.0))
#define C0   (2.99792458e8)
#define MU0  (4.0 * PI * 1e-7)
#define EPS0 (1.0 / (C0 * C0 * MU0))

// mixedmode で組める差動対の上限 (ポート数の半分まで。実用上は数対)
#define MM_MAXPAIR 32

// 誘電体 1 種あたりの分散極 (Debye + Lorentz) の上限 (広帯域の実測フィットでも数極で足りる)
#define DIEL_MAXPOLE 8
#define EPS  (1e-12)

#define NAMELEN 32

// セル・節点・観測点の総数の上限 (int の添字と size_t の確保量があふれない範囲)
#define MAXCELL 100000000

// 集中定数素子 (ノード id は非負整数、0 = GND)
typedef struct {int n1, n2; double val;} rc_t;                                // resistor / capacitor
typedef struct {char name[NAMELEN]; int n1, n2; double val;} ind_t;           // inductor
typedef struct {char name1[NAMELEN], name2[NAMELEN]; int l1, l2; double k;} mut_t;  // M = k*sqrt(L1*L2)
typedef struct {int n1, n2, isvsrc, ibr; double amp, phase;} src_t;           // phase [deg]
typedef struct {int n1, n2; double z0;} port_t;
// 励振 (excitation = ポート番号 振幅[A] [位相deg]) : 遠方界・近傍界はポート解
// (ポート j に 1 A、他は開放) を重み w_j = 振幅 e^{j 位相} で重ね合わせた電流・電荷で
// 評価する。port は 0 始まり。行が無ければ従来どおり port #1 に 1 A
typedef struct {int port; double amp, phase;} exc_t;
// 芯の損失の Steinmetz の式 (steinmetz = k alpha beta [物体番号]) : P = k f^alpha B^beta [W/m^3] (f [Hz]、B は波高値 [T])。body は 1 始まり、0 = 全部の物体
typedef struct {int body; double k, alpha, beta;} stm_t;
// 芯の損失の電流の波形 (corewave = ポート番号 t1 i1 t2 i2 ...) : 1 周期の折れ線。t は周期に対する割合 (0 以上 1 未満、昇順)、i は [A]。port は 0 始まり
#define CW_MAX 48
typedef struct {int port, n; double t[CW_MAX], i[CW_MAX];} cwave_t;
// 直流重畳による芯の損失の倍率 (dcloss = 物体番号 H1 F1 H2 F2 ...) : 直流の |H| [A/m] (昇順) と steinmetz / iGSE の損失に掛ける比。
// 節点 0 = (0, 1)、1 .. n。body は 1 始まり、0 = 全部の物体
typedef struct {int body, n; double h[CW_MAX + 1], f[CW_MAX + 1];} dcl_t;
// 磁性体の飽和 (sat.c) : bsat = Bs [物体番号] (n = 0、js [T]) か、bhcurve = 物体番号 H1 B1 ... (節点 0 = 原点、1 .. n。j = B - μ0 H)
typedef struct {int body, n; double js, chi0, h[CW_MAX + 1], j[CW_MAX + 1], d[CW_MAX + 1];} satc_t;
typedef struct {int port; double amp;} dcb_t;     // 直流重畳 (dcbias = ポート番号 電流[A])。port は 0 始まり
// sparam : Touchstone ファイル (1.1 の .sNp / 2.0) の S パラメータを N ポートの素子にする
#define SP_FNLEN 256
typedef struct {
	char   fn[SP_FNLEN];          // ファイル名 (カレントディレクトリからの相対 / 絶対)
	int    np;                    // ポート数
	int    *node;                 // [2*np] ポート i の端子 (node[2i] = +、node[2i+1] = -)
	int    nf;                    // ファイルの周波数点数
	double *freq;                 // [nf] 周波数 [Hz] (狭義単調増加)
	d_complex_t *s;               // [nf*np*np] P_ij = s[(k*np + i)*np + j] (行 = 応答、列 = 励振、P = S / Y / Z)
	double *zr;                   // [np] 基準抵抗 [ohm]
	int    ptype;                 // 0 = S、1 = Y [S]、2 = Z [ohm]、3 = H、4 = G (s[] の中身。Y / Z は規格化を外した値)
	int    off;                   // ポート電流の未知数の先頭 index (offB + 累積ポート数)
} sblock_t;
// 伝送線路 : 端子対 1 = (n1, n2)、端子対 2 = (n3, n4)。
//   tline = n1 n2 n3 n4 Z0 遅延 [損失dB]
//     無損失または無ひずみ線路 (Heaviside、R/L = G/C) : Z0 は実数、att = 10^(-dB/20) は
//     片道の振幅減衰で周波数に依らない
//   tline = n1 n2 n3 n4 rlgc 長さ R L G C [Rs [tanδ [内部L]]]
//     単位長さあたりの RLGC (rlgc = 1)。R(f) = R + Rs sqrt(f) (表皮効果)、
//     G(f) = G + w C tanδ (誘電損)。Z0 = sqrt((R+jwL)/(G+jwC)) と
//     γ = sqrt((R+jwL)(G+jwC)) は周波数ごとに複素数で決まる。
//     内部L = 1 (rsx) なら表皮効果を Rs sqrt(f) (1 + j) とし、内部リアクタンスも入れる
//   tline = n1 n2 n3 n4 coax 長さ a b c σ [εr [tanδ [σs]]]
//     同軸 (rlgc = 2) : 芯線の半径 a、シールドの内 / 外半径 b / c。導体の内部インピーダンスは
//     円筒の厳密解 (skin.c の zint_core / zint_tube)、L = mu0/2π ln(b/a)、C = 2π eps/ln(b/a)
typedef struct {
	int    n1, n2, n3, n4;
	double z0, td, att;
	int    rlgc;
	double len, r, l, g, c, rs, tand;
	int    rsx;
	double fd[3];                 // tline_diel : tanδ と C を与える周波数、分散の下限 / 上限 (fd[0] = 0 なら一定)
	double ra, rb, rc, sigma, sigs;   // coax の寸法 [m] と芯線 / シールドの導電率 [S/m]
} tline_t;
// 導体断面
//   SHAPE_ROUND = 丸線 (半径 a)
//   SHAPE_BAR   = 角線 (幅 w x 厚さ t)  — 細線 (等価半径) として扱う
//   SHAPE_PLATE = 面導体のセル (幅 wid の帯 = リボン) — 面積分で扱う
//   SHAPE_POLY  = 三角形メッシュ由来の平面多角形セル — 多角形面積分で扱う
#define SHAPE_ROUND 0
#define SHAPE_BAR   1
#define SHAPE_PLATE 2
#define SHAPE_POLY  3

// 多角形セルの最大頂点数 (disk 中心の双対セルは 2 x nsec なので nsec <= 32)
#define POLY_MAX 64

typedef struct {
	double x1[3], x2[3];
	int    shape;
	double radius, width, thick, sigma;
	int    ndiv;
	// bar の断面分割 (分割数w x 分割数t、0 / 1 = 分割なし)。分割すると長さ方向の
	// 各区間を断面の体積セル (Hoer-Love) の並列に置き換える。幅方向は z x 軸
	// (水平、軸が z と平行なら x)、厚み方向は 軸 x 幅
	int    ndivw, ndivt;
} wire_t;

// 構造格子でメッシュ化する平面パネル (quad / disk)。
// plate (直交矩形格子) の一般化 : セルは平面多角形になり、多角形の
// 幾何二重積分 (polygon.c) で結合する。
//   PANEL_QUAD : 凸な一般四辺形 (双一次写像の ndiva x ndivb 格子)
//   PANEL_DISK : 円板 (中心 + nring リング x nsec セクタの極格子)
#define PANEL_QUAD 0
#define PANEL_DISK 1
typedef struct {
	int    kind;
	double v[12];                 // quad の 4 頂点 (一周順)
	double org[3], nrm[3];        // disk の中心と法線
	double radius;
	int    ndiva, ndivb;          // quad の分割数 / disk は (nring, nsec)
	double thick, sigma;
	int    grading;               // 1 = 縁寄せ格子 (wire_build が p->grading を写す)
	int    ndivt;                 // 厚み方向の分割数 (0 / 1 = 1 層。>= 2 で各セルを
	                              // 法線方向に重ねた体積セルの並列にする : plate の層と同じ)
} panel_t;

// らせん / 円形ループ (helix = cx cy cz ax ay az sx sy sz ピッチ 巻数 半径 導電率 分割数 [n1 n2])
// 直線の wire 列に展開する生成子。幾何段以降は wire と区別しないので、ここには
// ログ用の記録だけを残す。始点 s から軸 (c を通り ax 方向) の周りを +ax に対して
// 右ねじ (反時計回り) に回り、1 周ごとに pitch だけ +ax 方向へ進む
// (pitch < 0 = 左巻き、0 = 平面ループ)。コイル半径は s と軸の距離。
typedef struct {
	double c[3];                  // 軸上の点 (始点の回転面へ射影して中心にする)
	double ax[3];                 // 軸方向 (単位ベクトル)
	double s[3], e[3];            // 始点・終点 (導体上)
	double pitch, turns, radius;
	double len;                   // 折れ線の全長 [m]
	int    nseg;                  // 区間数 (= ceil(分割数 x 巻数))
	int    iwire;                 // 展開した wire の先頭索引 (p->wire)
	int    nstart, nend;          // 端点に付けたノード id (-1 = 無し)
} helix_t;

// 近傍界の観測格子 (nearfield = x1 y1 z1 x2 y2 z2 n1 n2 n3)。
// 角 x1 から角 x2 まで各軸を n 分割した (n1+1)(n2+1)(n3+1) 点。
// n = 0 の軸は分割せず x1 側の座標に固定する (点 / 線 / 面 / 体を 1 行で書ける)。
typedef struct {
	double p1[3], p2[3];
	int    n[3];
} nf_t;

// 平面矩形導体 : o + s*ea + t*eb (s, t は 0..1)
// ndivt >= 2 で厚み方向にも分割し、セルを体積バー (Hoer-Love) として扱う。
// ndivt = 1 (既定) は従来どおりリボン (面積分) 1 層。
typedef struct {
	double org[3], ea[3], eb[3];
	double thick, sigma;
	int    ndiva, ndivb, ndivt;
} plate_t;

// 誘電体ブリック (Ruehli の過剰容量による誘電体 PEEC)。
// org を底面の角として o + s*ea + t*eb + u*thick*n (n = ea x eb 方向、
// s,t,u は 0..1) の直方体を占める (plate と違い法線方向へ片側に押し出す)。
// 3 方向の枝 (体積セル) に過剰容量 C_e = eps0 (epsr-1) A/len を直列に置き、
// 節点の束縛電荷が電位係数 P に参加する。導体と接する面のノードは
// nodetol マージで導体ノードと共有される。
#define POLE_DEBYE   0
#define POLE_LORENTZ 1
#define POLE_DRUDE   2
#define POLE_SIGMA   3
typedef struct {
	double org[3], ea[3], eb[3];
	double thick, epsr, tand;
	// 多極分散 : epsr*(f) = eps_inf + sum_k chi_k(f)
	//   Debye 極   : chi_k = de[k]/(1 + j f/pf[k])
	//   Lorentz 極 : chi_k = de[k] pf[k]^2/(pf[k]^2 - f^2 + j f pg[k])
	//   Drude 項   : chi_k = -pf[k]^2/(f^2 - j f pg[k])   (pf = プラズマ周波数、
	//                pg = 衝突周波数 [Hz]。直流導電率 2 pi eps0 pf^2/pg)
	//   導電率     : chi_k = -j pde[k]/(w eps0)           (pde = sigma [S/m])
	// npole = 0 で分散なし。Debye 1 極は従来の単極と完全に同じ式になる。
	// Debye / Lorentz 極は f -> 0 で de[k] に戻るので、直流極限は
	// eps_inf + sum de[k] = epsr (パーサが一致を要求する)。Drude 項と導電率は
	// 直流で発散する (導電性) ので、この和に入れない。
	double epsinf;
	int    npole;
	double pf[DIEL_MAXPOLE];      // Debye : 緩和周波数 / Lorentz : 共振周波数 / Drude : プラズマ周波数 [Hz] (> 0)
	double pde[DIEL_MAXPOLE];     // Debye / Lorentz : 強度 de_k (> 0)、導電率 : sigma [S/m] (> 0)
	double pg[DIEL_MAXPOLE];      // Lorentz の減衰幅 / Drude の衝突周波数 g_k [Hz] (> 0)
	int    pkind[DIEL_MAXPOLE];   // POLE_DEBYE / POLE_LORENTZ / POLE_DRUDE / POLE_SIGMA
	int    ndiva, ndivb, ndivt;
} diel_t;

// 曲面の誘電体 (dsurf.c)。表面を平面のパネルに分け、束縛電荷を未知数にする (準静的)
#define DBODY_BALL 0
#define DBODY_ROD  1
#define PRISM_MAXHOLE 16              // 多角形の押し出しの窓の数の上限
#define DBODY_PRISM 2                 // 多角形の押し出し (磁性体だけ)
#define DS_MAXPAN  8000               // 表面パネルの総数の上限
typedef struct {
	int    kind;
	double c1[3], c2[3];          // 球の中心 / 円柱の軸の両端
	double r, ri;                 // 半径、円筒の内半径 (0 = 中実)
	int    n[3];                  // 球 : 正二十面体の辺の分割 / 円柱 : 軸・周・端面の半径方向の分割
	int    grade;                 // 1 = 円柱の軸・端面の分割を縁に寄せる (磁性体)
	diel_t mat;                   // 材料 (epsr / tand / 分散だけを使う)。磁性体 (mball / mrod) は epsr が比透磁率、tand が tanδμ
	int    nt;                    // 磁性体の透磁率の表 (mu_table_read) の点数 (0 = 表を使わない)
	double *tab;                  // [3 nt] f [Hz], μ', μ''
	double satk;                  // 直流重畳 : μ - 1 を縮める比 (0 = 直流重畳なし)
	double hdc, bdc;              // 直流の動作点 : |H| [A/m] と |B| [T] の実効値
	double chs;                   // 直流の動作点の割線の χ = B/(μ0 H) - 1 (物体ごとに 1 つの μ のとき)
	// 多角形の押し出し (c1, c2 = 端面の外接長方形の中心、r = 外接円の半径。prism_check() が決める)
	double ax[3][3], thick, h;    // 面内の軸 u, v と押し出しの向き (単位ベクトル)、厚さ、パネルの目標の辺長
	int    npoly;
	double *poly, area;           // [2 npoly] 輪郭の (u, v)。外形は反時計回り、窓 (穴) は時計回り。面積は窓を除いたもの
	int    nhole, cst[PRISM_MAXHOLE + 2]; // 窓の数と、輪郭 k (0 = 外形) の最初の点 cst[k] .. cst[k + 1] - 1
} dbody_t;

// 多角形の押し出しの端面の三角形分割 (prism.c)
typedef struct {
	int    nb, np, nt;            // 境界の点 (x の先頭)、点、三角形の数
	int    *next, *cont;          // [nb] 境界の次の点、輪郭の番号
	double *x;                    // [2 np]
	int    *v;                    // [3 nt] 反時計回り
} pmesh_t;

// 窓のまわりの循環の界 (prism.c)
typedef struct {
	int    nh, ns;                // 窓の数、積分路の線分の数
	double *q;                    // [nh x nh] Q_kl = ∫ h_k・h_l dV
	double *h;                    // [nh x nt x 2] 三角形ごとの h_k の (u, v) 成分
	double *seg;                  // [4 ns] 積分路 (磁束関数の等高線) の線分の (u, v)。向きは窓を左に見る
	int    *sk;                   // [ns] 線分の属する窓
} pharm_t;

// 分割後の 1 セル。導体電流 (枝) にも電荷セルにも使う。
// wid = 0 なら細線フィラメント、wid > 0 なら幅 wid の帯 (リボン)。
// リボンは x1->x2 を軸、wv を面内の横方向単位ベクトルとする矩形。
typedef struct {
	int    n1, n2;
	double x1[3], x2[3];
	double len;
	int    shape;
	double radius, width, thick;
	double wid, wv[3];            // リボンの幅と横方向単位ベクトル
	int    vol;                   // 1 = 体積セル (断面 wid x thick の矩形バー)
	// 多角形セル (npv > 0 のとき有効) : 平面多角形の頂点リング pv と
	// 扇分割の基点 papex (セルはこの点から星形)。wid = 面積/len。
	int    npv;
	double papex[3];
	double pv[3 * POLY_MAX];
	double aL, aP;                // 細線の等価半径 : インダクタンス用 (GMD) / 容量用
	double area, perim;           // 断面積・周長 (DC 抵抗・表皮効果)
	double sigma;
	double res;                   // DC 抵抗 = len / (sigma * area)
	int    diel;                  // 1 = 誘電体セル (枝の直列インピーダンスは下記)
	// 複素比誘電率 epsr* の過剰分 (epsr* - 1) を枝に載せる :
	//   Y = jw eps0 (epsr*(f) - 1) A/len  ->  Z = 1/Y
	// 非分散 (極が無い) : epsr* = epsr (1 - j tand) は周波数に依らないので
	// 事前計算した cexc / gexc を使う (Y = w (gexc + j cexc))。
	// 分散 (極がある)   : 多極 Debye / Lorentz は材料 (diel_t) 側が持つので、セルは
	//   その索引 didx だけ持つ。mna.c が周波数ごとに gfac から Y を組む。
	double cexc;                  // eps0 (epsr - 1) area / len       [F]
	double gexc;                  // eps0 epsr tand area / len        [F] (損失側)
	double gfac;                  // eps0 area / len [F] (分散モデル用の幾何係数)
	int    didx;                  // 誘電体ブリックの索引 (p->diel)。diel = 1 のときだけ有効
	int    nend;                  // 線導体の電荷サブセル : 節点側の端 (0 = x1、1 = x2)
} seg_t;

// 多導体の伝送線路 (mtl.c) : n 本の信号導体 + 基準導体。
//   mtl = 長さ 基準1 基準2 a1 b1 [a2 b2 ...]   (ai = 端 1、bi = 端 2 の節点)
//   mtl_l / mtl_c / mtl_r / mtl_rs / mtl_g = 単位長さあたりの行列の下三角 (直前の mtl に付く)
//   mtl_tand = tanδ
#define MTL_MAXN 8
#define MTL_MAXLAY 4                 // mtl_coat の層の数の上限
#define GP_MAXGRP    48          // 斜めの地板の反射の群の大きさの上限
#define MTL_MAXSUB   8           // mtl_sub の層の数の上限
typedef struct {
	int    n;                     // 信号導体の数
	int    *node;                 // [2*n+2] a1 b1 a2 b2 ... 基準1 基準2
	double len;
	double *l, *c, *r, *rs, *g, *cd; // [n*n] (l が確保の先頭、残りはその続き。cd = 被覆があるときの C tanδ)
	double tand;
	double fd[3];                 // mtl_diel (tline_t の fd と同じ)
	int    setl, setc;            // mtl_l / mtl_c が与えられた
	int    setr;                  // mtl_r / mtl_rs が与えられた
	// 断面の寸法で書く形 (xsect.c が l / c / r / rs を作る)
	int    nwx;                   // mtl_wire で与えた導体の数 (0 = 行列で書く形)
	double wx[3 * MTL_MAXN];      // 中心 x, y と半径
	int    bar;                   // mtl_bar : 断面が矩形 (1)。bx を使う (nwx も n になる)
	double bx[4 * (MTL_MAXN + 1)]; // 中心 x, y、幅、厚さ (最後は基準の角線)
	int    ref;                   // 基準導体 : 4 = 角線 / 1 = 地板 y = 0 / 2 = 丸線 / 3 = 円筒シールド
	double refp[3];               // 2 : x, y, r / 3 : 内半径、厚さ (0 = 省略)
	int    skin;                  // mtl_skin : 1 = 直流から高周波まで厳密な Zs (xs_zs)
	struct xskin_t *xk;           // その係数 (xsect.c が確保、xs_free で解放)
	int    ncoat;                 // mtl_coat の組の数 (0 = 被覆なし、n + 1 なら最後は基準の丸線)
	int    nlay;                  // 被覆の層の数 (mtl_coat の行数、内側から)
	double coat[MTL_MAXLAY][2 * (MTL_MAXN + 1)]; // 層ごとの外半径と比誘電率
	double tandc;                 // 被覆の tanδ の最大値 (tand と違う層があれば tand と違う値)
	int    ntandl;                // mtl_tand に書いた層の tanδ の数
	double tandl[MTL_MAXLAY];     // 層ごとの tanδ (mtl_tand の 2 個目から、省略した層は前の値と同じ)
	int    nsub;                  // mtl_sub の行数 (0 = 基板なし)
	double sub[MTL_MAXSUB][3];    // mtl_sub : 地板から順に誘電体の層の厚さ、比誘電率、tanδ (mtl_bar だけ)
	int    usecd;                 // 1 = 誘電損は材料ごとの重み付き (cd)、0 = C tanδ
	double er, sig, sigr;         // 比誘電率、導電率 (信号導体、基準導体。0 = 損失なし)
	int    off;                   // 端子電流の未知数の先頭 (端 1 が off + i、端 2 が off + n + i)
} mtl_t;

typedef struct {
	char   title[BUFSIZ];

	// ネットリスト
	int    nres, ncap, nind, nmut, nsrc, nport, nwire, nplate, npanel, ndiel, nnodexyz;
	int    nhelix;
	helix_t *helix;               // [nhelix] らせんの記録 (wire 列は p->wire に展開済み)
	plate_t *plate;
	panel_t *panel;
	diel_t *diel;
	int    ndbody;                // 曲面の誘電体 (dball / drod)
	dbody_t *dbody;
	struct dsurf_t *dsf;          // その表面パネル (dsurf_build)
	int    nmbody;                // 磁性体 (mball / mrod、msurf.c)
	dbody_t *mbody;
	struct msurf_t *msf;          // 透磁率の分散か場の計算があるときの、周波数によらない行列 (msurf_lp)
	d_complex_t *msx, *msxpw;     // 磁化の状態 (msurf_state) [nfreq x nport x n]、平面波 [nfreq x n]。遠方界・近傍界のとき
	rc_t   *res, *cap;
	ind_t  *ind;
	mut_t  *mut;
	src_t  *src;
	int    nexc;                  // excitation の行数 (0 = port #1 に 1 A)
	exc_t  *exc;                  // [nexc] 励振の重み
	int    ntl;                   // tline の本数
	tline_t *tl;                  // [ntl] 伝送線路
	int    nml;                   // mtl の個数
	mtl_t  *ml;                   // [nml] 多導体の伝送線路
	int    nsb;                   // sparam の個数
	sblock_t *sb;                 // [nsb] Touchstone の S パラメータ素子 (sparam.c)
	port_t *port;
	wire_t *wire;
	int    *ncid;                 // node = : ノード id
	double *ncxyz;                // node = : 座標 (フラット [3*i])

	// ワイヤ形状から導出
	int    nseg;
	seg_t  *seg;
	d_complex_t *lp;              // 部分インダクタンス密行列 (フラット [i*nseg+j])
	int    lpwarn;                // |k| > 1 警告を出したか

	// 容量性 PEEC (capacitance = 1 のときのみ)
	// 電荷セル (幾何段で作る : ワイヤは半区間、面導体は節点の双対矩形)
	int    nchg;                  // 電荷セルの個数
	seg_t  *chg;                  // [nchg] 電荷セル
	int    *chgnode;              // [nchg] 電荷セルが属するノード id
	int    ncell;                 // 容量セル (= 幾何ノード) 数
	int    *cellid;               // [ncell] セルのノード id
	int    *cellof;               // [nchg] 電荷セル -> セル index
	double *carea;                // [ncell] セルの長さ (細線) / 面積 (面導体)
	int    *csoff;                // [ncell+1] セル -> 電荷サブセル (CSR 風)
	int    *csidx;                // [nchg] サブセル番号
	double *cpt;                  // [3*ncell] セルの代表点 (クラスタツリー用)
	d_complex_t *cmat;            // [ncell*ncell] 節点容量行列 C = P^-1
	// basis = 1 (区分線形の電流基底、basis.c) の結合 : 区間パルスと節点セルの
	// 傾斜関数の間の K [nseg*ncell]、傾斜関数どうしの X [ncell*ncell] (mu0/4pi 込み)
	d_complex_t *bk;
	d_complex_t *bx;
	                              // (compression = 1 では作らない : 電荷が未知数)
	int    clogged;               // 総容量をログ出力したか
	int    blogged;               // basis = 1 の結合をログ出力したか

	// 形状ノード表 (座標マージ用)
	int    ngnode;
	int    *gid;
	char   *guse;                 // 節点を導体・ブリックの格子が使っている [ngnode]
	double *gxyz;                 // フラット [3*i]

	// MNA 番号付け
	int    maxid;                 // 使用された最大ノード id (自動採番含む)
	int    nnode;                 // 基準ノードを除く行列ノード数
	int    refnode;               // 基準ノード id
	int    *nodemap;              // [maxid+1] : id -> 行列 index / -1 = 基準 / -2 = 未使用
	int    offL, offV, offS;      // 枝電流の先頭 index (L 素子 / 電圧源 / ワイヤ区間)
	int    offT;                  // 伝送線路の端子電流の先頭 index (線路 i は offT+2i, offT+2i+1)
	int    offB;                  // sparam のポート電流の先頭 index (素子 b は sb[b].off から np 個)
	int    offM;                  // mtl の端子電流の先頭 index (sparam の後、素子 b は ml[b].off から 2n 個)
	int    offQ;                  // セル電荷の先頭 index (compression = 1 の容量性
	                              // PEEC のみ。それ以外は nunknown と同値 = 未使用)
	int    nunknown;

	// 掃引・オプション
	double f0, f1;
	int    nfreq;
	int    flog;                  // frequency ... log : 対数 (等比) 掃引
	double nodetol, gmin;
	int    skin;                  // skineffect = 1 : 表皮効果 + 内部インダクタンス
	int    capacitance;           // capacitance = 1 : 容量性 PEEC (電位係数)
	int    retardation;           // retardation = 1 : 遅延 (フルウェーブ PEEC)
	int    accel;                 // acceleration = 1 : 掃引で LU を再利用する GMRES
	int    dist;                  // distribution = 1 : 電流・電荷分布を出力
	int    gp;                    // groundplane : 無限 PEC 地板 (鏡像法) が 1 枚以上ある
	// 地板の面 (互いに直交する x / y / z = 一定の面を 3 枚まで)。面 k は
	// 軸 gpax[k] (0 = x, 1 = y, 2 = z) が gpc[k] の面で、導体は + 側に置く。
	// 鏡像は面の部分集合 m (ビット k = 面 k で反射、1 .. 2^ngp - 1) ごとに 1 つで、
	// 電流・電荷の符号は (-1)^(反射の回数)
	int    ngp;
	int    gpax[3];
	double gpc[3];
	int    gppair;                // 平行な 2 枚目の面がある面の番号 (-1 = 無い)
	int    ngo;                   // groundplane = normal ... の行数 (0 = 全部軸に垂直)
	double gon[3][4];             // その単位法線 (導体側を向く) と原点からの距離
	int    ngimg;                 // 斜めの面があるときの鏡像の数 (gp_group が作る。0 = 使わない)
	double gpm[GP_MAXGRP][13];    // 鏡像の変換 x -> M x + t (M 9 個、t 3 個) と符号
	double gpd;                   // その間隔 (2 枚目は gpc + gpd)
	int    ffnth, ffnph;          // farfield = 分割数theta 分割数phi (0 = 無効)
	int    nnf;                   // nearfield = ... の行数 (0 = 無効)
	nf_t   *nf;                   // [nnf] 観測格子
	// 混合モード S (mixedmode = p1 n1 [p2 n2 ...]) : 差動対 k は単端ポート
	// mmport[2k] (正側) と mmport[2k+1] (負側)。0 始まり。nmm = 0 で無効
	int    nmm;
	int    mmport[2 * MM_MAXPAIR];
	int    pw;                    // planewave : 平面波入射 (外部界励振)
	double pwth, pwph;            // 平面波の到来方向 (theta, phi) [deg] (1 波目)
	int    pwpol;                 // 偏波 : 1 = theta 偏波、2 = phi 偏波 (1 波目)
	double pwamp, pwphase;        // 振幅 [V/m] と位相 [deg] (1 波目 : leff / RCS の規格化)
	// planewave の行ごとの入射波 (複数行で同時入射 = 重ね合わせ)。[0] は上の 1 波目と同じ
	int    npw;
	double pwi_th[PW_MAX], pwi_ph[PW_MAX], pwi_amp[PW_MAX], pwi_phase[PW_MAX];
	int    pwi_pol[PW_MAX];
	int    tran;                  // transient = 1 : 過渡応答 (掃引の逆フーリエ変換)
	double tranatt;               // 帯域端でのガウス励振の減衰 [dB] (既定 40)
	int    grading;               // grading = 1 : 面格子の縁寄せ (plate/quad 余弦、disk 正弦)
	int    basis;                 // basis = 1 : 区分線形の電流基底 (細線のみ、basis.c)
	int    spice;                 // spice = 1 : 準静的な等価回路を SPICE ネットリストに出す (spice.c)
	int    tsver;                 // touchstone = 2 : peec.sNp に加えて Touchstone 2.0 (peec.ts) も書く
	int    nstm;                  // steinmetz の行数 (0 で無効)
	stm_t  *stm;                  // [nstm] Steinmetz の係数
	int    ncw;                   // corewave の行数 (0 で無効)
	cwave_t *cw;                  // [ncw] 電流の波形
	int    ndcl;                  // dcloss の行数 (0 で無効)
	dcl_t  *dcl;                  // [ndcl] 直流による損失の倍率
	int    ndc;                   // dcbias の行数 (0 で無効)
	dcb_t  *dc;                   // [ndc] 直流の電流
	int    satn;                  // satcells : 場所ごとの飽和の、厚さ方向の層の数 (0 = 物体ごとに 1 つの μ)
	int    dsport, dsdiv;         // dcsweep : 直流を振るポート (0 始まり) と分割数 (0 で無効)
	double dsi[2], dsfreq;          // dcsweep : 電流の範囲 [A] と周波数 [Hz] (0 = 掃引の最初)
	int    dcspice;               // dcspice = 1 : λ(I) を非線形インダクタの SPICE サブサーキットに書く (li.cir)
	int    dcfield;               // dcfield = 1 : nearfield の点の直流の B (bdc.csv)
	struct satv_t *vsf;           // その要素 (satv_setup)
	int    nsat;                  // 飽和の曲線の数
	satc_t *sat;                  // [nsat] 物体ごとの B-H 曲線 (body は 1 始まり、入力の直後だけ 0 = 残り全部)
	int    ncf;                   // corefield = n : 磁性体の中の B と磁気損失 (core.csv) の分割数 (0 で無効)
	int    passchk;               // passivity = 1 : S の最大特異値と非対称性 (passivity.csv)
	int    vfnp;                  // vectfit = npoles [S|Y|Z] [iterations] : 有理関数近似 (vfit.csv、0 で無効)
	int    vfpar;                 // 近似するパラメータ 'S' (既定) / 'Y' / 'Z' / 'V' (平面波の誘起電圧)
	int    vfspice;               // vfspice = 1 : Y の有理モデルを SPICE のサブサーキットに書く (vfit.cir)
	int    vfweight;              // vfweight = 1 : 当てはめの重みを 1/|H| にする (相対誤差の最小二乗)、0 = 一様
	int    vfpassive;             // vfpassive = 1 : S / Y / Z の有理モデルの受動性を全周波数で検査、2 : 受動化もする
	int    vftran;                // vftran = tstop samples tr [width [tf]] : 有理モデルの時間応答の区間数 (0 で無効)
	double vftstop;               // 計算する時間の長さ [s]
	double vftr, vftw, vftf;      // 台形波の立上り・平坦部・立下り [s] (vftw < 0 : ステップ)
	int    vfnwav;                // vftran = tstop samples table ファイル [単位] [repeat 周期] : 折れ線の点の数 (0 = 台形波)
	double *vfwav, vfrep;         // [2 vfnwav] 時刻 [s] と値、周期 [s] (0 = 繰り返さない)
	int    vfiter;                // 極の同定の反復回数 (既定 10)
	int    spsect;                // spice の 3 個目 : 損失のある線路の分割数 (0 = 損失のある線路は拒否)
	double spkmin;                // spice の結合係数の打ち切り (|k| <= spkmin は省く、既定 0)
	int    compress;              // compression = 1 : 部分インダクタンスを H 行列で圧縮
	double ctol;                  // ACA の相対許容誤差 (既定 1e-6)
	struct hmat_t *hlp;           // 圧縮された Lp (compress = 1 のときのみ)

	// 結果
	d_complex_t *zin;             // [nport * nfreq] 各ポートの入力インピーダンス
	// 多ポートの Z 行列と S 行列 (どちらも [ifreq][i][j] = [(ifreq*nport + i)*nport + j])
	// Z はポート j に 1A を注入し (他ポートは開放) ポート i の電圧を読んで得る。
	// S は電力波の定義 (Kurokawa) でポートごとの実数基準抵抗 z0 から変換する。
	d_complex_t *zmat;            // [nfreq * nport * nport]
	d_complex_t *smat;            // [nfreq * nport * nport]
	// 分布 (distribution = 1 のときのみ)。port #1 を 1A で励振したときの値。
	// ポート j に 1A を注入したときの値。添字は DIDX / QIDX を使う。
	d_complex_t *segi;            // [nfreq * nport * nseg]  区間電流 [A]
	d_complex_t *cellq;           // [nfreq * nport * ncell] セル電荷 [C] (capacitance = 1)
	// 平面波入射 (planewave) : 各ポートの端子電圧 [V] と誘起電流 [A]
	// (ポート間に素子が無ければ端子電圧 = 開放端電圧 Voc)
	d_complex_t *voc;             // [nport * nfreq]
	d_complex_t *segipw;          // [nfreq * nseg] 誘起区間電流 (distribution = 1 / nearfield)
	d_complex_t *cellqpw;         // [nfreq * ncell] 誘起セル電荷 (nearfield + capacitance = 1)
} peec_t;

// Z / S 行列の添字 (周波数 ifreq、行 i、列 j)
#define ZIDX(p, ifreq, i, j) ((size_t)((ifreq) * (p)->nport + (i)) * (p)->nport + (j))

// 分布の添字 (周波数 ifreq、励振ポート j、セル m)
#define DIDX(p, ifreq, j, m) ((size_t)((ifreq) * (p)->nport + (j)) * (p)->nseg + (m))
#define QIDX(p, ifreq, j, m) ((size_t)((ifreq) * (p)->nport + (j)) * (p)->ncell + (m))

// 掃引周波数 (ifreq = 0 ... nfreq-1)。flog = 1 なら等比 (対数) 掃引。
static inline double freq_at(const peec_t *p, int ifreq)
{
	if (p->nfreq <= 1) return p->f0;
	if (p->flog) {
		return p->f0 * pow(p->f1 / p->f0, (double)ifreq / (p->nfreq - 1));
	}
	return p->f0 + (p->f1 - p->f0) * ifreq / (p->nfreq - 1);
}

// sparam.c
int  sp_read(sblock_t *b, char *msg, size_t nmsg);
void sp_interp(const sblock_t *b, double f, d_complex_t *s);
int  sp_covers(const sblock_t *b, double f);
void sp_free(sblock_t *b);

// mtl.c
void mtl_wave(const mtl_t *e, double omega, d_complex_t *zc, d_complex_t *pp);
const char *mtl_check(mtl_t *e);
void mtl_free(mtl_t *e);
d_complex_t diel_shape(double f, const double *fd);
double diel_hinf(const double *fd);
double diel_weight(const double *fd);
void mtl_modes(const mtl_t *e, double *tv, double *zm, double *td);

// xsect.c
const char *xs_matrices(mtl_t *e);
const char *xs_bars(mtl_t *e);
const char *xs_barskin(mtl_t *e);
void xs_zs(const struct xskin_t *k, double f, d_complex_t *zs);
int  xs_toobig(const mtl_t *e, double f);
void xs_free(struct xskin_t *k);

// utils.c
int  tokenize(char *str, const char *tokensep, char *token[], int maxtoken);
int  str_real(const char *s, double *v);     // 語全体が有限の実数なら 1
int  str_int(const char *s, int *v);         // 語全体が int に入る整数 (1e3 も可) なら 1

// input_data.c
int  input_data(FILE *fp, FILE *fp_log, peec_t *p);
void peec_free(peec_t *p);   // peec_t の動的配列を一括解放する

// wire.c
int  wire_build(peec_t *p, FILE *fp_log);

// surface.c
double rect_potential(const seg_t *s, const double *pt);
double ribbon_static(const seg_t *s1, const seg_t *s2, int nsub, int nq);
d_complex_t ribbon_corr(const seg_t *s1, const seg_t *s2, double kw, int nsub);

// volume.c
int    bar_use_hl(const seg_t *s1, const seg_t *s2);
double bar_pair(const seg_t *s1, const seg_t *s2);

// polygon.c
// セルの求積点列の最大数 (POLY_MAX 三角形 x 4 分割 x 7 点)
#define POLY_NQMAX (POLY_MAX * 4 * 7)
int  cell_qpts(const seg_t *s, int nsub, int n7, double *px, double *wt);
double poly_area(const seg_t *s);
double poly_potential(const seg_t *s, const double *pt);
double cell_potential(const seg_t *s, const double *pt);
double poly_static(const seg_t *s1, const seg_t *s2, int nsub, int n7);
d_complex_t poly_corr(const seg_t *s1, const seg_t *s2, double kw);

// hmatrix.c — クラスタツリー + ACA による低ランク圧縮
// (前方宣言。実体は hmatrix.c 内。peec_t は不完全型のポインタで持つ)
struct hmat_t;
// カーネルの 1 要素 (i, j は元の番号、kw = 波数。0 で準静的)
typedef d_complex_t (*hmat_entry_fn)(void *ctx, int i, int j, double kw);
// 汎用の構築 : 幾何は代表点 pts[3n] だけ、カーネルは fn だけで決まる
struct hmat_t *hmat_build_gen(int n, const double *pts,
	hmat_entry_fn fn, void *ctx, double kw, double tol,
	const char *label, FILE *fp_log);
// 部分インダクタンス Lp (区間セル) / 電位係数 P (電荷セル) の薄いラッパ
struct hmat_t *hmat_build(peec_t *p, double f, FILE *fp_log);
struct hmat_t *hmat_build_pot(peec_t *p, double f, FILE *fp_log);
void hmat_free(struct hmat_t *h);
// y = Lp x (圧縮された部分インダクタンス行列。ブロック順は決定的でスレッド不変)
void hmat_matvec(const struct hmat_t *h, const d_complex_t *x, d_complex_t *y);
// 葉クラスタの列挙 (前処理用) : 葉 r の対角ブロック (m x m 行優先) を返す
int  hmat_nleaf(const struct hmat_t *h);
const d_complex_t *hmat_leaf_block(const struct hmat_t *h, int r,
	const int **idx, int *m);
double hmat_memory_mb(const struct hmat_t *h);
double hmat_dense_mb(int n);

// partial.c
const char *gp_group(peec_t *p);                        // 斜めの地板 : 反射の群を作る (作れなければ理由)
int    gp_nimg(const peec_t *p);                       // 鏡像の個数 2^ngp (2 GP_NSHIFT + 1) - 1 (平行な面が無ければ 2^ngp - 1)
double gp_zcut(const peec_t *p);                       // 平行な 2 面 : 静的な鏡像の級数を切った高さ Z
void   gp_mode(double D, double zc, double kw, double rho, double z, double zs, d_complex_t gd[3], d_complex_t gn[3]);
void   gp_corr(const peec_t *p, int m, double kw, const double *x, const double *y, d_complex_t gd[4], d_complex_t gn[4]);
d_complex_t gp_pair(const peec_t *p, const seg_t *s1, const seg_t *s2, const double *t1, const double *t2, double kw);
double gp_sign(const peec_t *p, int m);                                  // 鏡像 m の電流・電荷の符号
void   gp_pt(const peec_t *p, int m, double *x);        // 点 x を鏡像 m へ (その場で)
void   gp_vec(const peec_t *p, int m, double *v);       // 方向 v を鏡像 m へ (その場で)
int    gp_hasax(const peec_t *p, int ax);               // 軸 ax の面があるか
void   seg_image(const peec_t *p, const seg_t *s, int m, seg_t *out);
// 部分インダクタンス行列の 1 要素 (i, j は区間番号)。圧縮の ACA から呼ぶ。
d_complex_t lp_entry(const peec_t *p, int i, int j, double kw);
double neumann_self(double l, double a);
double neumann_pair(const seg_t *s1, const seg_t *s2, double a1, double a2);
d_complex_t neumann_self_k(const seg_t *s, double a, double kw);
d_complex_t neumann_pair_k(const seg_t *s1, const seg_t *s2, double a1, double a2, double kw);
double lp_self(double l, double a);
void lp_fill(peec_t *p, double f, FILE *fp_log);

// 平面波 1 波 (pw_waves)
typedef struct {
	double rh[3];                 // 到来方向 (単位ベクトル)
	double ev[3];                 // 偏波 (単位ベクトル)
	d_complex_t e0;               // 複素振幅 [V/m] (原点での値)
} pw_wave_t;

// dsurf.c
d_complex_t diel_eps(const diel_t *dl, double f);
int  dsurf_lossy(const peec_t *p);
int  dsurf_build(peec_t *p, FILE *fp_log);
int  dsurf_pot(const peec_t *p, double f, const d_complex_t *ig, d_complex_t *pmat);
void dsurf_free(struct dsurf_t *d);
// 表面の分割 (msurf.c と共通)
struct dsurf_t *surf_mesh(const peec_t *p, const dbody_t *body, int nb, const char *key);
const seg_t *surf_panels(const struct dsurf_t *d, const int **first);
int  surf_nested(const struct dsurf_t *d);
int  brick_overlap(const peec_t *p, const dbody_t *body, int nb);
int  brick_in_prism(const peec_t *p, const struct dsurf_t *d);
int  surf_touch(const struct dsurf_t *d, const seg_t *s, int skip, int *near);
double solid_angle(const seg_t *s, const double *r);
double rod_frame(const dbody_t *b, double *t, double *u, double *w);
double rod_pos(int grade, int i, int n, double l, double s, int one);

// prism.c
const char *prism_check(dbody_t *b);
double prism_width(const dbody_t *b);
int  prism_mesh(const dbody_t *b, pmesh_t *m);
int  prism_nz(const dbody_t *b);
void prism_mesh_free(pmesh_t *m);
int  tri_adjacency(int nt, const int *v, int *n);
int  prism_harm(const dbody_t *b, const pmesh_t *m, pharm_t *o);
void prism_harm_free(pharm_t *o);
int  dsurf_lowrank(const peec_t *p, double f);
d_complex_t dsurf_invenv(const peec_t *p, int h);
d_complex_t dsurf_entry(const peec_t *p, int i, int j);
void dsurf_apply(const peec_t *p, const d_complex_t *x, d_complex_t *y);
int  dsurf_bound(const peec_t *p, double f, const d_complex_t *q, const pw_wave_t *w, int nw, double kw, d_complex_t *x);
int  dsurf_vinc(const peec_t *p, double f, const pw_wave_t *w, int nw, double kw, d_complex_t *v);
const seg_t *dsurf_panels(const peec_t *p, int *np);
void dsurf_dipole(const peec_t *p, const d_complex_t *x, d_complex_t *mom);
void dsurf_ff_add(const peec_t *p, const d_complex_t *mom, double omega, double kw, const double rh[3], d_complex_t nv[3]);

// msurf.c
int  msurf_lp(peec_t *p, FILE *fp_log);
d_complex_t msurf_mu(const dbody_t *b, double f);
double msurf_mu0(const dbody_t *b);
int  msurf_hrms(const peec_t *p, const double *cur, const double *chi, double *h);
int  msurf_disp(const peec_t *p);
int  msurf_dcq(const peec_t *p, const double *cur, const double *c1, int self, double q[3], double *ve);
const d_complex_t *msurf_lp0(const peec_t *p);
int  msurf_field(const peec_t *p);
int  msurf_rhs(const peec_t *p, double f, const pw_wave_t *w, int nw, double kw, d_complex_t *b);
int  msurf_dc(peec_t *p, const double *cur, const double *chi, d_complex_t *x);
int  msurf_nstate(const peec_t *p);
int  msurf_state(const peec_t *p, const d_complex_t *cur, const pw_wave_t *w, int nw, double kw, d_complex_t *x);
void msurf_ff_add(const peec_t *p, const d_complex_t *x, double kw, const double rh[3], d_complex_t nv[3]);
void msurf_nf_add(const peec_t *p, const d_complex_t *x, double omega, const double *pt, d_complex_t *ev, d_complex_t *hv);
void msurf_b(const peec_t *p, const d_complex_t *cur, const d_complex_t *x, const double *pt, d_complex_t *bv);

// sat.c
int    sat_setup(satc_t *c, double mur);
int    sat_bias(peec_t *p, FILE *fp_log);
int    sat_sweep(peec_t *p, FILE *fp_log);
double sat_j(const satc_t *c, double h, double *dj);
double sat_g(const satc_t *c, double h);
const satc_t *sat_curve(const peec_t *p, int body);
double dcl_factor(const dcl_t *c, double h);

// satv.c
int    satv_setup(peec_t *p, FILE *fp_log);
int    satv_bias(peec_t *p, const double *cur, const satc_t **cv, double f, FILE *fp_log);
int    satv_freq(peec_t *p, double f);
int    satv_ncell(const peec_t *p);
int    satv_dcq(peec_t *p, const double *cur, const double *c1, int self, double q[3], double *s);
const d_complex_t *satv_lp0(const peec_t *p);
#define SATV_NST 8                    // satv_state() の要素 1 個の状態の数
int    satv_state(const peec_t *p, const d_complex_t *cur, const pw_wave_t *w, int nw, double kw, d_complex_t *x);
int    satv_rhs(const peec_t *p, double f, const pw_wave_t *w, int nw, double kw, d_complex_t *b);
void   satv_ff_add(const peec_t *p, const d_complex_t *x, double kw, const double rh[3], d_complex_t nv[3]);
void   satv_nf_add(const peec_t *p, const d_complex_t *x, double omega, const double *pt, d_complex_t *ev, d_complex_t *hv);
void   satv_b(const peec_t *p, const d_complex_t *cur, const d_complex_t *x, const double *pt, d_complex_t *bv);
int    satv_cell(const peec_t *p, int k, double *q);
double satv_hdc(const peec_t *p, int k);
double satv_loss(const peec_t *p, int k, double f, const d_complex_t *x);
void   satv_free(struct satv_t *m);

// igse.c
int    igse_times(const peec_t *p, double *t, double *cur);
double igse_ki(const stm_t *s);
double igse_loss(const stm_t *s, double ki, double f, int n, const double *t, const double *b, double *work, double *bpp);

double cell_field(const seg_t *s, const peec_t *p, int im, const double *x, double *h);
double tri_field(const double *y0, const double *y1, const double *y2, const double *x, double w, double *h);
void branch_field(const seg_t *s, const peec_t *p, int im, const double *x, double *o);
int  msurf_vmat(const peec_t *p, int n, const seg_t *pan, const int (*lay)[3], double *v);
#define MS_NQ (7 * 16)                // 三角形の求積点の数の上限 (tri_quad)
int  tri_quad(int lv, double (*q)[4]);
double ddotn(int n, const double *a, const double *b);
void dfsub(int n, const double *l, double *x);
int  dchol(int n, double *a);
int  mu_table_read(dbody_t *b, const char *fn, double unit, char *msg, size_t nmsg);
int  msurf_freq(peec_t *p, double f);
void   msurf_reset(peec_t *p);
void msurf_free(struct msurf_t *m);

// potential.c
int  pot_fill(peec_t *p, double f, FILE *fp_log);
int  pot_cells(peec_t *p);                    // 容量セルの構成 (幾何のみ、1 回)
// 電位係数行列の 1 要素 (i, j はセル番号)。圧縮の ACA から呼ぶ。
d_complex_t pot_entry(const peec_t *p, int i, int j, double kw);

// skin.c
d_complex_t zint_round(double len, double a, double sigma, double freq);
d_complex_t zint_core(double a, double sigma, double freq);
d_complex_t zint_tube(double b, double c, double sigma, double freq);
void refl_core(double a, double sigma, double freq, int mm, d_complex_t *g);
void refl_tube(double b, double c, double sigma, double freq, int mm, d_complex_t *g);
d_complex_t zint_bar(double len, double area, double perim, double sigma, double freq);
d_complex_t zint_seg(const seg_t *s, double freq);

// mna.c
// Lp ブロックを除いた MNA の疎な部分 (三つ組)。compression = 1 の行列フリー
// 経路で使う。同一 (i, j) の重複は加算として扱う。
typedef struct {
	int *ri, *ci;                 // [nnz] 行・列
	d_complex_t *val;             // [nnz]
	int  nnz, cap;
} mna_sparse_t;

/*
圧縮ブロック : 密なカーネル行列で結合した未知数の塊 (行列フリー経路)

  Lp : off = offS、n = nseg、  scale = -j omega
  P  : off = offQ、n = ncell、 scale = 1
*/
typedef struct {
	int off, n;
	const struct hmat_t *h;
	d_complex_t scale;
} hblock_t;

#define HBLK_MAX 2                    // Lp と P

int  mna_numbering(peec_t *p, FILE *fp_log);
void mna_assemble(const peec_t *p, double f, d_complex_t *a);
void mna_sparse(const peec_t *p, double f, mna_sparse_t *sp);
void mna_sparse_free(mna_sparse_t *sp);
// 行列フリーの y = A x (疎部 + 圧縮ブロック)。work は max(blk[].n) 以上
void mna_apply(const peec_t *p, const mna_sparse_t *sp,
	const hblock_t *blk, int nblk,
	const d_complex_t *x, d_complex_t *y, d_complex_t *work);
void mna_rhs_port(const peec_t *p, int iport, d_complex_t *b);
void mna_rhs_sources(const peec_t *p, d_complex_t *b);
// 平面波 (planewave) の 1 波 : E(r) = e0 ev exp(+j k rh・r)、伝搬方向は -rh
int  pw_waves(const peec_t *p, double kw, pw_wave_t *w);   // w は PW_WMAX 個
int  mna_rhs_planewave(const peec_t *p, double f, d_complex_t *b);
double pw_advance(const peec_t *p);

// lu.c
int  lu_decomp(int n, d_complex_t *a, int *piv);
void lu_solve(int n, const d_complex_t *a, const int *piv, d_complex_t *b);

// sparse.c — 疎行列 LU (最小次数順序 + Gilbert-Peierls、前処理の Schur 補元用)
struct sparse_lu_t;
// 三つ組から A を組んで LU 分解する (重複は加算)。NULL = 失敗
struct sparse_lu_t *slu_build(int n, int nnz, const int *ri, const int *ci,
	const d_complex_t *val);
void slu_free(struct sparse_lu_t *s);
void slu_solve(const struct sparse_lu_t *s, d_complex_t *b);   // b <- A^-1 b
size_t slu_nnz(const struct sparse_lu_t *s);

// precond.c — 葉ブロック消去 + 回路 Schur 補元の前処理 (compression = 1)
struct precond_t;
struct precond_t *pc_build(const peec_t *p, const mna_sparse_t *sp,
	const hblock_t *blk, int nblk);
void pc_free(struct precond_t *pc);
void pc_apply(const struct precond_t *pc, d_complex_t *b);   // b <- M^-1 b
double pc_memory_mb(const struct precond_t *pc);

// iterative.c
int  gmres_solve(int n, const d_complex_t *a, const d_complex_t *alu, const int *piv,
	d_complex_t *b, double tol);
// 行列フリー GMRES (compression = 1)。収束すれば反復数、しなければ -1
int  gmres_hmat(const peec_t *p, const mna_sparse_t *sp,
	const hblock_t *blk, int nblk,
	const struct precond_t *pc, d_complex_t *b, double tol);

// solve.c
int  solve(peec_t *p, FILE *fp_log);

// output.c
void output_zin(const peec_t *p, FILE *fp_log);
int  output_csv(const peec_t *p, const char *fn);
void output_spara(const peec_t *p, FILE *fp_log);
int  output_touchstone(const peec_t *p);
int  output_touchstone2(const peec_t *p, const char *fn);
int  output_passivity(const peec_t *p, const char *fn, FILE *fp_log);
// vfit.c
double sym_eig(double *a, int n, double *v);         // 実対称行列の固有値 (巡回 Jacobi 法、最小値を返す。vfit.c)
int  output_vectfit(const peec_t *p, const char *fn, FILE *fp_log);
int  output_mixed(const peec_t *p, const char *fn, FILE *fp_log);
int  output_dist(const peec_t *p, const char *fn);
int  output_pw(const peec_t *p, const char *fn, FILE *fp_log);

// output.c : 励振の重み (excitation) による重ね合わせ
// base はポート 0 の解 (周波数 ifreq の区画の先頭)、ポート j は base + j*n
const d_complex_t *exc_mix(const peec_t *p, const d_complex_t *base, int n, d_complex_t *buf);
double exc_pin(const peec_t *p, int ifreq);

// basis.c (basis = 1 : 区分線形の電流基底)
int  basis_fill(peec_t *p, double f, FILE *fp_log);
// 平面波の右辺 : 電荷行に <chi_n, E_inc> を足す
void basis_rhs_planewave(const peec_t *p, double kw, const pw_wave_t *w, int nw, d_complex_t *b);
// 遠方界の放射ベクトルに傾斜関数の寄与 (振幅 j omega q_n) を足す
void basis_ff_add(const peec_t *p, const d_complex_t *q, double omega, double kw,
	const double rh[3], d_complex_t nv[3]);

// spice.c (spice = 1 : 準静的な PEEC 等価回路の SPICE ネットリスト)
const char *spice_lines(const peec_t *p);
int  output_spice(const peec_t *p, const char *fn, FILE *fp_log);

// farfield.c
int  output_far(const peec_t *p, const char *fn, FILE *fp_log);
int  output_farpw(const peec_t *p, const char *fn, FILE *fp_log);

// nearfield.c
int  output_core(const peec_t *p, const char *fn, FILE *fp_log);
int  output_bdc(const peec_t *p, const double *cur, const d_complex_t *x, FILE *fp_log);
int  output_near(const peec_t *p, const char *fn, const char *fnpw, FILE *fp_log);

// transient.c
int  output_tran(const peec_t *p, const char *fn, FILE *fp_log);
int  wave_table_read(peec_t *p, const char *fn, double unit, char *msg, size_t nmsg);
int  output_vftran(const peec_t *p, const char *fn, int ncol, const d_complex_t *pole, const int *kind,
	const double *x, int nl, double w0, FILE *fp_log);

#endif		// _PEEC_H_
