/*
mna.c

修正節点解析 (MNA)
未知数の並び : [節点電位 (基準除く) | i_L (L 素子) | i_V (電圧源) | i_T (伝送線路の
端子電流、1 本 2 個) | i_B (sparam のポート電流) | i_S (ワイヤ区間)]
ワイヤ区間の枝方程式 : v_a - v_b - R_k i_k - jw Σ_m Lp[k][m] i_m = 0
*/

#include "peec.h"

static void markused(int *used, int id)
{
	used[id] = 1;
}

int mna_numbering(peec_t *p, FILE *fp_log)
{
	const int nid = p->maxid + 1;
	int *used = (int *)malloc((size_t)nid * sizeof(int));
	memset(used, 0, (size_t)nid * sizeof(int));

	for (int i = 0; i < p->nres; i++) {
		markused(used, p->res[i].n1);
		markused(used, p->res[i].n2);
	}
	for (int i = 0; i < p->ncap; i++) {
		markused(used, p->cap[i].n1);
		markused(used, p->cap[i].n2);
	}
	for (int i = 0; i < p->nind; i++) {
		markused(used, p->ind[i].n1);
		markused(used, p->ind[i].n2);
	}
	for (int i = 0; i < p->nsrc; i++) {
		markused(used, p->src[i].n1);
		markused(used, p->src[i].n2);
	}
	for (int i = 0; i < p->ntl; i++) {
		markused(used, p->tl[i].n1);
		markused(used, p->tl[i].n2);
		markused(used, p->tl[i].n3);
		markused(used, p->tl[i].n4);
	}
	for (int b = 0; b < p->nsb; b++) {
		for (int i = 0; i < 2 * p->sb[b].np; i++) {
			markused(used, p->sb[b].node[i]);
		}
	}
	for (int b = 0; b < p->nml; b++) {
		for (int i = 0; i < (2 * p->ml[b].n) + 2; i++) {
			markused(used, p->ml[b].node[i]);
		}
	}
	for (int i = 0; i < p->nport; i++) {
		markused(used, p->port[i].n1);
		markused(used, p->port[i].n2);
	}
	for (int i = 0; i < p->nseg; i++) {
		markused(used, p->seg[i].n1);
		markused(used, p->seg[i].n2);
	}

	// 基準ノード
	// - 容量性 PEEC を使うときは無限遠が電位の基準になる。実ノードを接地すると
	//   そこから無限遠へ電荷が逃げる経路ができ、構造の総電荷が保存しなくなる。
	//   遅延ありのときこれは放射抵抗の打ち消し (sum q = 0) を壊し、Rin が負に
	//   なるので、node 0 (= 無限遠) 以外は基準にしない。
	//   node 0 が未使用ならどの実ノードも消去しない (容量が電位を確定させる)。
	// - それ以外は従来どおり : ノード 0、無ければ port #1 の n2 (浮遊回路の特異回避)
	const int usecap = (p->capacitance && (p->ncell > 0));
	p->refnode = (usecap || used[0]) ? 0 : p->port[0].n2;

	p->nodemap = (int *)malloc((size_t)nid * sizeof(int));
	int idx = 0;
	for (int id = 0; id < nid; id++) {
		if (id == p->refnode) {
			p->nodemap[id] = -1;
		}
		else if (!used[id]) {
			p->nodemap[id] = -2;
		}
		else {
			p->nodemap[id] = idx++;
		}
	}
	p->nnode = idx;
	free(used);

	// 電圧源の枝番号
	int nvsrc = 0;
	for (int i = 0; i < p->nsrc; i++) {
		if (p->src[i].isvsrc) {
			p->src[i].ibr = nvsrc++;
		}
	}

	p->offL = p->nnode;
	p->offV = p->offL + p->nind;
	p->offT = p->offV + nvsrc;
	p->offB = p->offT + (2 * p->ntl);
	int nbp = 0;
	for (int b = 0; b < p->nsb; b++) {
		p->sb[b].off = p->offB + nbp;
		nbp += p->sb[b].np;
	}
	p->offM = p->offB + nbp;
	int nml = 0;
	for (int b = 0; b < p->nml; b++) {
		p->ml[b].off = p->offM + nml;
		nml += 2 * p->ml[b].n;
	}
	p->offS = p->offM + nml;
	p->nunknown = p->offS + p->nseg;

	/*
	圧縮経路 (compression = 1) の容量性 PEEC は電荷 q を陽な未知数にする。

	密経路は節点ブロックに jw C (C = P^-1) を積むが、P の逆行列は密で
	O(ncell^2) のメモリと O(ncell^3) の時間を要し、圧縮の意味が無くなる。
	そこで逆行列を作らず、電荷を未知数に足して

	  KCL 行   : ... + jw q_i = 0
	  電荷行 i : sum_j P(i,j) q_j - v_i = 0

	と組む。電荷行から q = P^-1 v なので KCL には jw (C v)_i が入り、
	密経路と同じ系になる (基準ノードは v = 0 として列が落ちるだけ)。
	P は H 行列で持てるので密な逆行列は現れない。
	*/
	p->offQ = p->nunknown;
	// basis = 1 も同じ並び (電荷行に傾斜関数の結合 K / X を足す、basis.c)
	if ((p->compress || p->basis) && p->capacitance && (p->nchg > 0)) {
		if (pot_cells(p)) {
			printf("%s\n", "*** memory allocation error (potential cells)");
			return 1;
		}
		p->nunknown = p->offQ + p->ncell;
	}

	fprintf(fp_log, "MNA : %d nodes (reference = node %d), %d unknowns\n",
		p->nnode + 1, p->refnode, p->nunknown);

	return 0;
}

/*
誘電体セルの直列インピーダンス (分極電流の枝)

  Z = 1/Y,  Y = jw eps0 (epsr*(f) - 1) A/len

非分散 (極なし) : epsr* = epsr (1 - j tand) は周波数に依らないので
事前計算済みの cexc / gexc から Y = w (gexc + j cexc)。
分散 (極あり) : 多極 Debye / Lorentz
  epsr*(f) = eps_inf + sum_k chi_k(f)
  Debye   : chi_k = de_k/(1 + j f/f_k)
  Lorentz : chi_k = de_k f_k^2/(f_k^2 - f^2 + j f g_k)
          = de_k/(1 - q^2 + j q r)   (q = f/f_k、r = g_k/f_k)
(各項が因果的で Kramers-Kronig を満たすので、和も満たす)。
  Drude   : chi_k = -fp_k^2/(f^2 - j f g_k)   (導電性 : 直流導電率 2 pi eps0 fp^2/g)
  導電率  : chi_k = -j sigma/(w eps0)          (Drude の g -> 無限大の極限)
Debye 極が 1 個で de = epsr - eps_inf のときが従来の単極で、式は完全に同じ
(Lorentz 極の分岐は Debye 極の式に触らない : 既存入力は bit 互換)。
epsr* = a + jb (b <= 0) とすると
  Y = jw eps0 gfac (a - 1 + jb) = w eps0 gfac (-b + j(a - 1))
で、-b >= 0 が損失のコンダクタンスになる。極ごとの寄与は
  Debye   : b_k = -de_k q/(1 + q^2) <= 0
  Lorentz : b_k = -de_k q r/((1 - q^2)^2 + (q r)^2) <= 0
  Drude   : b_k = -(fp/f)^2 (g/f)/(1 + (g/f)^2) <= 0
  導電率  : b_k = -sigma/(w eps0) <= 0
なので、和も必ず損失側に入る。Drude / 導電率の項は f -> 0 で -b が 1/f で
発散するが、Y = w eps0 gfac (-b + ...) の w が打ち消して Y -> sigma A/len
(有限) に収まる (分極電流の枝が伝導電流の枝になる)。Lorentz では a - 1 が負 (共振の少し上で
epsr' < 1) になり得て、そのとき枝のサセプタンスは誘導性になる
(-b > 0 が残るので Y は 0 にならず、Z = 1/Y は有限)。
*/
static d_complex_t zint_diel(const peec_t *p, const seg_t *s, double omega, double f)
{
	const diel_t *dl = &p->diel[s->didx];
	if (dl->npole > 0) {
		const d_complex_t er = diel_eps(dl, f);
		return d_inv(d_complex(omega * s->gfac * (-er.i),
		                       omega * s->gfac * (er.r - 1)));
	}

	return d_rmul(1 / omega, d_inv(d_complex(s->gexc, s->cexc)));
}

/*
スタンプの行き先

密行列 (従来) と三つ組リスト (compression = 1 の行列フリー経路) の両方に
同じ組み立てコードから書けるようにする。sp != NULL のときは Lp ブロックを
除いた疎な部分だけを三つ組で集める (Lp は H 行列が持つ)。
*/
typedef struct {
	d_complex_t *a;               // 密行列 (NULL なら疎リスト)
	int          n;
	mna_sparse_t *sp;
} sink_t;

// a[i*n+j] += v (i, j < 0 は基準ノード : スキップ)
static void stamp(sink_t *s, int i, int j, d_complex_t v)
{
	if ((i < 0) || (j < 0)) return;
	if (s->a != NULL) {
		s->a[(size_t)i * s->n + j] = d_add(s->a[(size_t)i * s->n + j], v);
		return;
	}
	mna_sparse_t *sp = s->sp;
	if (sp->nnz >= sp->cap) {
		sp->cap = sp->cap ? (2 * sp->cap) : 1024;
		sp->ri  = (int *)realloc(sp->ri, (size_t)sp->cap * sizeof(int));
		sp->ci  = (int *)realloc(sp->ci, (size_t)sp->cap * sizeof(int));
		sp->val = (d_complex_t *)realloc(sp->val, (size_t)sp->cap * sizeof(d_complex_t));
	}
	sp->ri[sp->nnz] = i;
	sp->ci[sp->nnz] = j;
	sp->val[sp->nnz] = v;
	sp->nnz++;
}

// 複素平方根 (主値 : 実部 >= 0)
static d_complex_t tl_csqrt(d_complex_t z)
{
	const double m = sqrt(d_abs(z));
	const double a = 0.5 * atan2(z.i, z.r);
	return d_complex(m * cos(a), m * sin(a));
}

/*
RLGC 線路の特性インピーダンスと透過 (tline ... rlgc / coax)

  Zs = R + Rs sqrt(f) + j w L       (直列 : DC 抵抗 + 表皮効果 + インダクタンス)
     表皮効果の内部リアクタンスを入れるなら (rsx = 1) Rs sqrt(f) (1 + j)。抵抗だけだと
     実部と虚部が Kramers-Kronig の関係を満たさず、応答が因果的にならない
     coax なら Z_core(f) + Z_tube(f) + j w L (skin.c の円筒の厳密解)
  Yp = G + w C tanδ + j w C         (並列 : 漏れ + 誘電損 + 容量。tline_diel なら G + j w C (1 + tanδ h(f))、mtl.c)
  Z0 = sqrt(Zs/Yp)、γ = sqrt(Zs Yp) (どちらも主値 : Re >= 0 で受動・減衰側)
  T  = e^{-γ len}

一様な TEM 線路の電信方程式の解は、複素 Z0 でも入射波 (v + Z0 i)/2 と
反射波 (v - Z0 i)/2 に分かれて b1 = T a2、b2 = T a1 になるので、進行波の
スタンプはそのまま使える (Z0 が実数・T = att e^{-j w td} の場合はその特例)。
*/
static void tl_rlgc(const tline_t *t, double omega, d_complex_t *zc, d_complex_t *tt)
{
	const double f = omega / (2 * PI);
	d_complex_t zs = d_complex(t->r + (t->rs * sqrt(f)), omega * t->l);
	if (t->rsx) zs.i += t->rs * sqrt(f);
	if (t->rlgc == 2) {
		zs = d_add(zs, d_add(zint_core(t->ra, t->sigma, f), zint_tube(t->rb, t->rc, t->sigs, f)));
	}
	d_complex_t yp = d_complex(t->g + (omega * t->c * t->tand), omega * t->c);
	if (t->fd[0] > 0) {
		const d_complex_t h = diel_shape(f, t->fd);
		yp = d_complex(t->g - (omega * t->c * t->tand * h.i), omega * t->c * (1 + (t->tand * h.r)));
	}
	*zc = tl_csqrt(d_div(zs, yp));
	const d_complex_t gl = d_rmul(t->len, tl_csqrt(d_mul(zs, yp)));
	const double ea = exp(-gl.r);
	*tt = d_complex(ea * cos(gl.i), -ea * sin(gl.i));
}

// 共通の組み立て。skiplp = 1 なら密なカーネルブロック (Lp / P) を飛ばす
static void assemble(const peec_t *p, double f, sink_t *s, int skiplp)
{
	const double omega = 2 * PI * f;
	const double kw = p->retardation ? (2 * PI * f / C0) : 0;
	const int *map = p->nodemap;

	// gmin (指定時のみ : 全ノード対地コンダクタンス)
	if (p->gmin > 0) {
		for (int i = 0; i < p->nnode; i++) {
			stamp(s, i, i, d_complex(p->gmin, 0));
		}
	}

	// resistor
	for (int i = 0; i < p->nres; i++) {
		const int i1 = map[p->res[i].n1];
		const int i2 = map[p->res[i].n2];
		const d_complex_t y = d_complex(1 / p->res[i].val, 0);
		stamp(s, i1, i1, y);
		stamp(s, i2, i2, y);
		stamp(s, i1, i2, d_rmul(-1, y));
		stamp(s, i2, i1, d_rmul(-1, y));
	}

	// capacitor
	for (int i = 0; i < p->ncap; i++) {
		const int i1 = map[p->cap[i].n1];
		const int i2 = map[p->cap[i].n2];
		const d_complex_t y = d_complex(0, omega * p->cap[i].val);
		stamp(s, i1, i1, y);
		stamp(s, i2, i2, y);
		stamp(s, i1, i2, d_rmul(-1, y));
		stamp(s, i2, i1, d_rmul(-1, y));
	}

	// inductor (枝電流)
	for (int i = 0; i < p->nind; i++) {
		const int i1 = map[p->ind[i].n1];
		const int i2 = map[p->ind[i].n2];
		const int r = p->offL + i;
		stamp(s, i1, r, d_complex(1, 0));
		stamp(s, r, i1, d_complex(1, 0));
		stamp(s, i2, r, d_complex(-1, 0));
		stamp(s, r, i2, d_complex(-1, 0));
		stamp(s, r, r, d_complex(0, -omega * p->ind[i].val));
	}

	// mutual (M = k sqrt(L1 L2)、ドットは各 inductor の n1 側)
	for (int i = 0; i < p->nmut; i++) {
		const int r1 = p->offL + p->mut[i].l1;
		const int r2 = p->offL + p->mut[i].l2;
		const double m = p->mut[i].k * sqrt(p->ind[p->mut[i].l1].val * p->ind[p->mut[i].l2].val);
		stamp(s, r1, r2, d_complex(0, -omega * m));
		stamp(s, r2, r1, d_complex(0, -omega * m));
	}

	// 電圧源 (枝電流、右辺は mna_rhs_sources で設定。ポート解析時は短絡として働く)
	for (int i = 0; i < p->nsrc; i++) {
		if (!p->src[i].isvsrc) continue;
		const int i1 = map[p->src[i].n1];
		const int i2 = map[p->src[i].n2];
		const int r = p->offV + p->src[i].ibr;
		stamp(s, i1, r, d_complex(1, 0));
		stamp(s, r, i1, d_complex(1, 0));
		stamp(s, i2, r, d_complex(-1, 0));
		stamp(s, r, i2, d_complex(-1, 0));
	}

	/*
	伝送線路 (tline) : 端子電流 i1 は n1 -> 線路 -> n2、i2 は n3 -> 線路 -> n4
	(どちらも線路へ流れ込む向き、v1 = v(n1) - v(n2)、v2 = v(n3) - v(n4))。
	端子対ごとの入射波 a = (v + Z0 i)/2 と反射波 b = (v - Z0 i)/2 が
	b1 = T a2、b2 = T a1 (T = att e^{-j w td}) で結ばれる進行波 (Branin) の形

	  v1 - Z0 i1 - T (v2 + Z0 i2) = 0
	  v2 - Z0 i2 - T (v1 + Z0 i1) = 0

	で組む。Z / Y 行列の形 (cot, csc を含む) と違い w td = n pi で特異に
	ならず、対角は常に -Z0。T の偏角 -w td は exp(+j w t) 規約での遅延。
	各端子対の電流は行き帰りで等しい (同相の経路を作らない) ので、容量性
	PEEC の総電荷の保存 (不変条件 3) も壊さない。
	*/
	for (int i = 0; i < p->ntl; i++) {
		const tline_t *t = &p->tl[i];
		const int a1 = map[t->n1];
		const int b1 = map[t->n2];
		const int a2 = map[t->n3];
		const int b2 = map[t->n4];
		const int r1 = p->offT + (2 * i);
		const int r2 = r1 + 1;
		// 特性インピーダンス zc と透過 T = e^{-γ len}
		d_complex_t zc, tt;
		if (t->rlgc) {
			tl_rlgc(t, omega, &zc, &tt);
		}
		else {
			const double ph = omega * t->td;
			zc = d_complex(t->z0, 0);
			tt = d_complex(t->att * cos(ph), -t->att * sin(ph));
		}
		const d_complex_t mt = d_rmul(-1, tt);
		const d_complex_t mtz = d_rmul(-1, d_mul(zc, tt));
		const d_complex_t mz = d_rmul(-1, zc);
		// KCL : 端子電流は n1 (n3) から出て n2 (n4) へ戻る
		stamp(s, a1, r1, d_complex(1, 0));
		stamp(s, b1, r1, d_complex(-1, 0));
		stamp(s, a2, r2, d_complex(1, 0));
		stamp(s, b2, r2, d_complex(-1, 0));
		// v1 - Z0 i1 - T v2 - T Z0 i2 = 0
		stamp(s, r1, a1, d_complex(1, 0));
		stamp(s, r1, b1, d_complex(-1, 0));
		stamp(s, r1, r1, mz);
		stamp(s, r1, a2, mt);
		stamp(s, r1, b2, tt);
		stamp(s, r1, r2, mtz);
		// v2 - Z0 i2 - T v1 - T Z0 i1 = 0
		stamp(s, r2, a2, d_complex(1, 0));
		stamp(s, r2, b2, d_complex(-1, 0));
		stamp(s, r2, r2, mz);
		stamp(s, r2, a1, mt);
		stamp(s, r2, b1, tt);
		stamp(s, r2, r1, mtz);
	}

	/*
	sparam (Touchstone の S パラメータ素子) : ポート i の電流 I_i は n_i+ から素子へ
	流れ込み n_i- から戻る (tline の端子電流と同じ向き)。実の基準抵抗 Zr_i の
	電力波 a = (V + Zr I)/(2 sqrt(Zr))、b = (V - Zr I)/(2 sqrt(Zr)) で b = S a を

	  V_i - Zr_i I_i - Σ_j S_ij sqrt(Zr_i/Zr_j) (V_j + Zr_j I_j) = 0

	と 1 行ずつ組む (tline の進行波の形の一般化。S = [[0, T], [T, 0]]、Zr = Z0 で
	tline の 2 行に一致する)。Z / Y 行列を経由しないので開放・短絡 (S = ±1) でも
	係数は有界。Z / Y のファイルは V_i - Σ Z_ij I_j = 0 / Σ Y_ij V_j - I_i = 0 を
	そのまま組む。掃引周波数の値はファイルの隣接 2 点の線形補間 (sparam.c)。
	*/
	if (p->nsb > 0) {
		int mxp = 0;
		for (int b = 0; b < p->nsb; b++) {
			if (p->sb[b].np > mxp) mxp = p->sb[b].np;
		}
		d_complex_t *sm = (d_complex_t *)malloc((size_t)mxp * mxp * sizeof(d_complex_t));
		const double f = omega / (2 * PI);
		for (int b = 0; b < p->nsb; b++) {
			const sblock_t *e = &p->sb[b];
			const int np = e->np;
			sp_interp(e, f, sm);
			for (int i = 0; i < np; i++) {
				const int ai = map[e->node[2 * i]];
				const int bi = map[e->node[(2 * i) + 1]];
				const int ri = e->off + i;
				// KCL : I_i は n_i+ から出て n_i- へ戻る
				stamp(s, ai, ri, d_complex(1, 0));
				stamp(s, bi, ri, d_complex(-1, 0));
				// 行 i : Σ_j (cv_ij (v(n_j+) - v(n_j-)) + ci_ij I_j) = 0
				//   S : cv = δ - S~、ci = -(δ + S~) Zr_j (S~_ij = S_ij sqrt(Zr_i/Zr_j))
				//   Z : cv = δ、    ci = -Z_ij
				//   Y : cv = Y_ij、 ci = -δ
				//   H : 行 1 は V1 - h11 I1 - h12 V2 = 0、行 2 は I2 - h21 I1 - h22 V2 = 0
				//   G : 行 1 は I1 - g11 V1 - g12 I2 = 0、行 2 は V2 - g21 V1 - g22 I2 = 0
				for (int j = 0; j < np; j++) {
					const d_complex_t pij = sm[(i * np) + j];
					const double dij = (i == j) ? 1 : 0;
					d_complex_t cv, ci;
					if (e->ptype >= 3) {
						// 列 j の独立変数が電圧か (H : V2、G : V1)、行 i の従属変数が電圧か (H : V1、G : V2)
						const int vj = ((e->ptype == 3) == (j == 1)), vi = ((e->ptype == 3) == (i == 0));
						cv = d_complex(((i == j) && vi) ? 1 : 0, 0);
						ci = d_complex(((i == j) && !vi) ? 1 : 0, 0);
						if (vj) cv = d_sub(cv, pij);
						else ci = d_sub(ci, pij);
					}
					else if (e->ptype == 2) {
						cv = d_complex(dij, 0);
						ci = d_rmul(-1, pij);
					}
					else if (e->ptype == 1) {
						cv = pij;
						ci = d_complex(-dij, 0);
					}
					else {
						const d_complex_t st = d_rmul(sqrt(e->zr[i] / e->zr[j]), pij);
						cv = d_sub(d_complex(dij, 0), st);
						ci = d_rmul(-e->zr[j], d_add(d_complex(dij, 0), st));
					}
					const int aj = map[e->node[2 * j]];
					const int bj = map[e->node[(2 * j) + 1]];
					if ((cv.r != 0) || (cv.i != 0)) {
						stamp(s, ri, aj, cv);
						stamp(s, ri, bj, d_rmul(-1, cv));
					}
					if ((ci.r != 0) || (ci.i != 0)) {
						stamp(s, ri, e->off + j, ci);
					}
				}
			}
		}
		free(sm);
	}

	/*
	mtl (多導体の伝送線路、mtl.c) : tline の 2 行を行列にした
	  V1_i - Σ_j Zc_ij I1_j - Σ_j P_ij V2_j - Σ_j (P Zc)_ij I2_j = 0  (端 2 も同様)
	V は各端の基準導体に対する電圧。信号導体の電流の和は同じ端の基準導体へ戻る。
	*/
	for (int b = 0; b < p->nml; b++) {
		const mtl_t *e = &p->ml[b];
		const int n = e->n;
		d_complex_t *zc = (d_complex_t *)malloc((size_t)3 * n * n * sizeof(d_complex_t));
		d_complex_t *pp = &zc[n * n], *pz = &zc[2 * n * n];
		mtl_wave(e, omega, zc, pp);
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < n; j++) {
				d_complex_t t = d_complex(0, 0);
				for (int k = 0; k < n; k++) t = d_add(t, d_mul(pp[(i * n) + k], zc[(k * n) + j]));
				pz[(i * n) + j] = t;
			}
		}
		for (int t = 0; t < 2; t++) {                   // 端 t の行、o = 反対側の端
			const int o = 1 - t;
			const int rt = map[e->node[(2 * n) + t]], ro = map[e->node[(2 * n) + o]];
			for (int i = 0; i < n; i++) {
				const int row = e->off + (t * n) + i;
				const int ni = map[e->node[(2 * i) + t]];
				stamp(s, ni, row, d_complex(1, 0));
				stamp(s, rt, row, d_complex(-1, 0));
				stamp(s, row, ni, d_complex(1, 0));
				stamp(s, row, rt, d_complex(-1, 0));
				for (int j = 0; j < n; j++) {
					const d_complex_t pij = pp[(i * n) + j];
					stamp(s, row, e->off + (t * n) + j, d_rmul(-1, zc[(i * n) + j]));
					stamp(s, row, e->off + (o * n) + j, d_rmul(-1, pz[(i * n) + j]));
					stamp(s, row, map[e->node[(2 * j) + o]], d_rmul(-1, pij));
					stamp(s, row, ro, pij);
				}
			}
		}
		free(zc);
	}

	// ワイヤ区間 (枝電流 + 密な相互インダクタンスブロック)
	for (int k = 0; k < p->nseg; k++) {
		const int i1 = map[p->seg[k].n1];
		const int i2 = map[p->seg[k].n2];
		const int rk = p->offS + k;
		stamp(s, i1, rk, d_complex(1, 0));
		stamp(s, rk, i1, d_complex(1, 0));
		stamp(s, i2, rk, d_complex(-1, 0));
		stamp(s, rk, i2, d_complex(-1, 0));
		// 内部インピーダンス : 既定は DC 抵抗、skineffect = 1 で表皮効果 + 内部 L。
		// 誘電体セルは過剰分 (epsr* - 1) の直列インピーダンス (zint_diel)
		const d_complex_t zint = p->seg[k].diel
			? zint_diel(p, &p->seg[k], omega, f)
			: p->skin
			? zint_seg(&p->seg[k], f)
			: d_complex(p->seg[k].res, 0);
		stamp(s, rk, rk, d_rmul(-1, zint));
		if (skiplp) continue;
		for (int m = 0; m < p->nseg; m++) {
			// -j omega Lp (retardation = 1 のとき Lp は複素)
			stamp(s, rk, p->offS + m,
				d_mul(d_complex(0, -omega), p->lp[(size_t)k * p->nseg + m]));
		}
	}

	// 容量性 PEEC
	// (基準ノードは電位 0 なので stamp() 側で行・列とも落ちる)
	if (p->capacitance && (p->ncell > 0)) {
		if (p->offQ < p->nunknown) {
			// 電荷を陽な未知数にする (圧縮経路)。P ブロックは密なので
			// skiplp のときは H 行列に任せて飛ばす。
			for (int i = 0; i < p->ncell; i++) {
				const int mi = map[p->cellid[i]];
				const int ri = p->offQ + i;
				stamp(s, mi, ri, d_complex(0, omega));      // KCL に + jw q
				stamp(s, ri, mi, d_complex(-1, 0));         // 電荷行の - v
				if (skiplp) continue;
				for (int j = 0; j < p->ncell; j++) {
					stamp(s, ri, p->offQ + j, pot_entry(p, i, j, kw));
					if (p->ndbody > 0) stamp(s, ri, p->offQ + j, dsurf_entry(p, i, j));
				}
			}
			/*
			basis = 1 (区分線形の電流、basis.c) : 傾斜関数の振幅 c = j omega q を
			通じた vector potential の結合
			  KVL 行 k : - j omega Σ K_kn c_n           = + omega^2 K_kn q_n
			  電荷行 n : + j omega (Σ K_ln I_l + Σ X_nm c_m) = j omega K_ln I_l - omega^2 X_nm q_m
			*/
			if (p->basis && (p->bk != NULL)) {
				const int nc = p->ncell;
				const double w2 = omega * omega;
				for (int i = 0; i < nc; i++) {
					const int ri = p->offQ + i;
					for (int l = 0; l < p->nseg; l++) {
						const d_complex_t kv = p->bk[((size_t)l * nc) + i];
						stamp(s, ri, p->offS + l, d_mul(d_complex(0, omega), kv));
						stamp(s, p->offS + l, ri, d_rmul(w2, kv));
					}
					for (int j = 0; j < nc; j++) {
						stamp(s, ri, p->offQ + j, d_rmul(-w2, p->bx[((size_t)i * nc) + j]));
					}
				}
			}
		}
		else {
			// 密経路 : 節点ブロックに j omega C (C = P^-1)
			for (int i = 0; i < p->ncell; i++) {
				const int mi = map[p->cellid[i]];
				for (int j = 0; j < p->ncell; j++) {
					const int mj = map[p->cellid[j]];
					stamp(s, mi, mj,
						d_mul(d_complex(0, omega), p->cmat[(size_t)i * p->ncell + j]));
				}
			}
		}
	}
}

// 密行列に組み立てる (従来経路)
void mna_assemble(const peec_t *p, double f, d_complex_t *a)
{
	sink_t s;
	s.a = a;
	s.n = p->nunknown;
	s.sp = NULL;
	memset(a, 0, (size_t)p->nunknown * p->nunknown * sizeof(d_complex_t));
	assemble(p, f, &s, 0);
}

/*
Lp ブロックを除いた疎な部分を三つ組で集める (compression = 1)

Lp を除くと非零は要素あたり数個しか無い (接続行列 + 素子スタンプ + 内部
インピーダンスの対角) ので、O(N) で持てる。同じ (i, j) が複数回現れても
mna_apply() が加算するだけなので、重複は問題にならない。
*/
void mna_sparse(const peec_t *p, double f, mna_sparse_t *sp)
{
	sink_t s;
	s.a = NULL;
	s.n = p->nunknown;
	s.sp = sp;
	sp->nnz = 0;
	assemble(p, f, &s, 1);
}

void mna_sparse_free(mna_sparse_t *sp)
{
	free(sp->ri);
	free(sp->ci);
	free(sp->val);
	memset(sp, 0, sizeof(mna_sparse_t));
}

/*
行列フリーの行列ベクトル積 y = A x (compression = 1)

疎な部分は三つ組を足し込み、密なカーネルブロックは H 行列に任せる :
  区間電流 : y[offS + k] += -j omega sum_m Lp[k][m] x[offS + m]
  電荷     : y[offQ + i] +=          sum_j P[i][j]  x[offQ + j]

blk[] が「未知数の塊 (先頭 off、個数 n) + そのカーネルの H 行列 + 係数」を
表す。work は max(blk[].n) 以上の作業領域 (呼び出し側が使い回す)。
三つ組の加算順は登録順で固定、H 行列側もスレッド数不変なので、結果は
スレッド数によらずビット単位で一致する。
*/
void mna_apply(const peec_t *p, const mna_sparse_t *sp,
	const hblock_t *blk, int nblk,
	const d_complex_t *x, d_complex_t *y, d_complex_t *work)
{
	const int n = p->nunknown;

	memset(y, 0, (size_t)n * sizeof(d_complex_t));
	for (int e = 0; e < sp->nnz; e++) {
		y[sp->ri[e]] = d_add(y[sp->ri[e]], d_mul(sp->val[e], x[sp->ci[e]]));
	}
	for (int b = 0; b < nblk; b++) {
		if ((blk[b].h == NULL) || (blk[b].n <= 0)) continue;
		hmat_matvec(blk[b].h, &x[blk[b].off], work);
		for (int k = 0; k < blk[b].n; k++) {
			y[blk[b].off + k] = d_add(y[blk[b].off + k], d_mul(blk[b].scale, work[k]));
		}
	}
	// 曲面の誘電体の束縛電荷 (低ランク項)
	if (p->ndbody > 0) dsurf_apply(p, &x[p->offQ], &y[p->offQ]);
}

// ポート励振 : n1 に +1A 注入、n2 から -1A (Zin = V(n1) - V(n2))
void mna_rhs_port(const peec_t *p, int iport, d_complex_t *b)
{
	const int n = p->nunknown;
	const int i1 = p->nodemap[p->port[iport].n1];
	const int i2 = p->nodemap[p->port[iport].n2];

	memset(b, 0, (size_t)n * sizeof(d_complex_t));
	if (i1 >= 0) b[i1] = d_add(b[i1], d_complex(1, 0));
	if (i2 >= 0) b[i2] = d_sub(b[i2], d_complex(1, 0));
}

/*
平面波入射 (planewave) の右辺 — 外部界励振

導体表面の電界積分方程式 E_inc + E_scat = J/sigma を区間に沿って線積分すると

  v_a - v_b - Z_int i_k - jw sum_m Lp[k][m] i_m = -∫_k E_inc・dl

となる (左辺は mna_assemble() が組んだ枝方程式そのもの)。したがって区間 k の
行 (offS + k) に誘起起電力 -∫E_inc・dl を立てればよい。

平面波は到来方向 r^ = (theta, phi) から来るものとする (伝搬方向は -r^)。
exp(jwt) 系では E(r) = E0 e^ exp(+j k r^・r) で、区間内は直線かつ一定方向
なので線積分は厳密に評価できる :

  ∫E・dl = (E0 e^・t^) len exp(j k r^・rc) sinc(k len (r^・t^)/2)   (rc = 中点)

面セル (幅 wid、横方向 wv) では幅方向の平均にも同じ形の sinc が掛かる
(幅で規格化した Lp と同じ扱い)。多角形セルは wv を持たないので軸方向のみ
(セル寸法 << 波長 では差は O((kw)^2))。

地板 (groundplane) があるときは PEC 面での反射波を足す : 到来方向を面で鏡像に
し、偏波の面に平行な成分を反転・垂直成分を保存する。面上で接線成分が打ち消され
(partial.c の鏡像規約と同一)、位相は面上で一致するよう 2 k r^_a c だけずらす。
直交する複数の面では面の部分集合ごとに反射波が 1 つ (pw_waves())。
*/
static double pw_sinc(double x)
{
	return (fabs(x) < 1e-8) ? 1.0 : (sin(x) / x);
}

// 1 波ぶんの起電力 ∫E・dl
static d_complex_t pw_emf(const seg_t *s, const double *rh, const double *ev,
	d_complex_t e0, double kw)
{
	double tv[3], rc[3];
	for (int c = 0; c < 3; c++) {
		tv[c] = (s->x2[c] - s->x1[c]) / s->len;
		rc[c] = 0.5 * (s->x1[c] + s->x2[c]);
	}
	const double et = (ev[0] * tv[0]) + (ev[1] * tv[1]) + (ev[2] * tv[2]);
	const double rt = (rh[0] * tv[0]) + (rh[1] * tv[1]) + (rh[2] * tv[2]);
	const double rr = (rh[0] * rc[0]) + (rh[1] * rc[1]) + (rh[2] * rc[2]);

	double amp = et * s->len * pw_sinc(0.5 * kw * s->len * rt);

	// 幅方向の平均 (リボン・体積セル : wv が単位ベクトル)
	const double wl = sqrt((s->wv[0] * s->wv[0]) + (s->wv[1] * s->wv[1])
	                     + (s->wv[2] * s->wv[2]));
	if ((s->wid > 0) && (wl > 0)) {
		const double rw = ((rh[0] * s->wv[0]) + (rh[1] * s->wv[1])
		                 + (rh[2] * s->wv[2])) / wl;
		amp *= pw_sinc(0.5 * kw * s->wid * rw);
	}

	return d_rmul(amp, d_mul(e0, d_complex(cos(kw * rr), sin(kw * rr))));
}

/*
平面波を構成する波 (入射波と、地板があればその反射波) を返す。戻り値は波の数。
右辺 (mna_rhs_planewave) と近傍界の入射界 (nearfield.c) が同じ規約を使うための
共通部 : 到来方向・偏波・地板での反射の符号と位相をここ 1 箇所で決める。
*/
int pw_waves(const peec_t *p, double kw, pw_wave_t *w)
{
	int nw = 0;
	for (int iw = 0; iw < p->npw; iw++) {
		const double th = p->pwi_th[iw] * PI / 180;
		const double ph = p->pwi_ph[iw] * PI / 180;
		const double st = sin(th), ct = cos(th), cp = cos(ph), sp = sin(ph);
		const double rh[3] = {st * cp, st * sp, ct};
		const double thh[3] = {ct * cp, ct * sp, -st};
		const double phh[3] = {-sp, cp, 0};
		pw_wave_t *a = &w[nw++];
		for (int c = 0; c < 3; c++) {
			a->rh[c] = rh[c];
			a->ev[c] = (p->pwi_pol[iw] == 2) ? phh[c] : thh[c];
		}
		a->e0 = d_polar_deg(p->pwi_amp[iw], p->pwi_phase[iw]);

		// 反射波 (地板) : 面の部分集合 m ごとに 1 波。到来方向と偏波を幾何鏡像し、
		// 偏波に (-1)^|m| を掛ける (z 面 1 枚なら水平成分反転・垂直成分保存)。
		// 位相は面上で入射波と一致するよう Σ 2 k r^_a c_a だけずらす
		// (面が直交していれば反射は可換で、位相は面ごとの和になる)
		const pw_wave_t a0 = *a;
		for (int m = 1; m <= gp_nimg(p); m++) {
			pw_wave_t *b = &w[nw++];
			*b = a0;
			gp_vec(p, m, b->rh);
			gp_vec(p, m, b->ev);
			const double sg = gp_sign(p, m);
			for (int c = 0; c < 3; c++) {
				b->ev[c] = sg * b->ev[c];
			}
			double psi = 0;
			for (int k = 0; k < p->ngp; k++) {
				if ((m >> k) & 1) psi += 2 * kw * rh[p->gpax[k]] * p->gpc[k];
			}
			if (p->ngimg > 0) {
				// 斜めの面 : 鏡像の場 E(M^-1 (x - t)) の位相は -k (M r^)・t
				for (int c = 0; c < 3; c++) psi -= kw * b->rh[c] * p->gpm[m][9 + c];
			}
			b->e0 = d_mul(a0.e0, d_complex(cos(psi), sin(psi)));
		}
	}
	return nw;
}

int mna_rhs_planewave(const peec_t *p, double f, d_complex_t *b)
{
	const int n = p->nunknown;
	const double kw = 2 * PI * f / C0;

	memset(b, 0, (size_t)n * sizeof(d_complex_t));
	if (!p->pw) return 0;

	pw_wave_t w[PW_WMAX];
	const int nw = pw_waves(p, kw, w);

	for (int k = 0; k < p->nseg; k++) {
		// 入射波 (と地板の反射波) の起電力の和 : 線形なので同時入射は重ね合わせ
		d_complex_t emf = pw_emf(&p->seg[k], w[0].rh, w[0].ev, w[0].e0, kw);
		for (int iw = 1; iw < nw; iw++) {
			emf = d_add(emf, pw_emf(&p->seg[k], w[iw].rh, w[iw].ev, w[iw].e0, kw));
		}
		b[p->offS + k] = d_rmul(-1, emf);
	}
	if (p->ndbody > 0) {
		// 曲面の誘電体 : 分極が導体に作る電位 φ。電荷は q = C (V - φ) なので右辺に jω C φ
		// (電荷が未知数なら電荷行 P q - V = -φ)
		d_complex_t *v = (d_complex_t *)malloc((size_t)p->ncell * sizeof(d_complex_t));
		if ((v == NULL) || dsurf_vinc(p, f, w, nw, kw, v)) {
			printf("%s\n", "*** memory allocation error (planewave + dball / drod)");
			free(v);
			return 1;
		}
		const int qexp = (p->offQ < p->nunknown);
		for (int i = 0; i < p->ncell; i++) {
			if (qexp) {
				b[p->offQ + i] = d_sub(b[p->offQ + i], v[i]);
				continue;
			}
			const int m = p->nodemap[p->cellid[i]];
			for (int j = 0; (m >= 0) && (j < p->ncell); j++) {
				b[m] = d_add(b[m], d_mul(d_complex(0, 2 * PI * f), d_mul(p->cmat[((size_t)i * p->ncell) + j], v[j])));
			}
		}
		free(v);
	}
	// 磁性体 : 平面波で磁化した分が枝に作る起電力
	if (((p->msf != NULL) || (p->vsf != NULL)) && msurf_rhs(p, f, w, nw, kw, &b[p->offS])) {
		printf("%s\n", "*** memory allocation error (planewave + mball / mrod / mprism)");
		return 1;
	}
	// basis = 1 : 電荷行 (傾斜関数の試験) の右辺 + <chi_n, E_inc>
	basis_rhs_planewave(p, kw, w, nw, b);
	return 0;
}

/*
波面が最初に導体へ届く時刻と原点に届く時刻の差 [s] (正 = 導体が先)。
平面波の位相は原点基準なので、原点より波源側にある導体の応答は t < 0 に始まる。
有理モデル (安定な極) は t < 0 の応答を表せないので、当てはめの前にこの分だけ遅らせる。
*/
double pw_advance(const peec_t *p)
{
	double dmax = 0;
	int first = 1;
	for (int iw = 0; iw < p->npw; iw++) {
		const double th = p->pwi_th[iw] * PI / 180;
		const double ph = p->pwi_ph[iw] * PI / 180;
		const double rh[3] = {sin(th) * cos(ph), sin(th) * sin(ph), cos(th)};
		for (int k = 0; k < p->nseg; k++) {
			const seg_t *s = &p->seg[k];
			const double d1 = (rh[0] * s->x1[0]) + (rh[1] * s->x1[1]) + (rh[2] * s->x1[2]);
			const double d2 = (rh[0] * s->x2[0]) + (rh[1] * s->x2[1]) + (rh[2] * s->x2[2]);
			const double dw = 0.5 * s->wid * fabs((rh[0] * s->wv[0]) + (rh[1] * s->wv[1]) + (rh[2] * s->wv[2]));
			const double d = ((d1 > d2) ? d1 : d2) + dw;
			if (first || (d > dmax)) dmax = d;
			first = 0;
		}
		// 磁性体が先に磁化すれば、その界はすぐに (準静的) 導体へ届く
		for (int o = 0; o < p->nmbody; o++) {
			const dbody_t *b = &p->mbody[o];
			double d1 = 0, d2 = 0, l = 0, c = 0;
			for (int i = 0; i < 3; i++) {
				const double t = (b->kind != DBODY_BALL) ? (b->c2[i] - b->c1[i]) : 0;
				d1 += rh[i] * b->c1[i];
				d2 += rh[i] * (b->c1[i] + t);
				l += t * t;
				c += rh[i] * t;
			}
			const double s = (l > 0) ? sqrt(fmax(0, 1 - (c * c / l))) : 1;
			dmax = fmax(dmax, fmax(d1, d2) + (s * b->r));
		}
	}
	return dmax / C0;
}

// 独立電源励振 (isource : 電流は電源内部を n1 -> n2 に流れる = SPICE 規約)
void mna_rhs_sources(const peec_t *p, d_complex_t *b)
{
	const int n = p->nunknown;

	memset(b, 0, (size_t)n * sizeof(d_complex_t));
	for (int i = 0; i < p->nsrc; i++) {
		const src_t *s = &p->src[i];
		const d_complex_t v = d_polar_deg(s->amp, s->phase);
		if (s->isvsrc) {
			b[p->offV + s->ibr] = v;
		}
		else {
			const int i1 = p->nodemap[s->n1];
			const int i2 = p->nodemap[s->n2];
			if (i1 >= 0) b[i1] = d_sub(b[i1], v);
			if (i2 >= 0) b[i2] = d_add(b[i2], v);
		}
	}
}
