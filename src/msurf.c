/*
msurf.c

線形の磁性体 (mball = 球、mrod = 円柱・円筒 = 環状の芯、mprism = 多角形の押し出し) : 表面だけの準静的な扱い

磁性体は回路の未知数を増やさず、部分インダクタンス行列に ΔLp を足すだけなので、表皮効果・容量・多ポート・SPICE 出力は
そのまま使える。χ = μr - 1、G = 1/4πR、法線は外向き。枝 j (1 A) が真空中に作る磁界を、磁性体の中で H_j = ∇g_j + c_j h (+ w) と分ける。
h は中が空洞の芯 (円筒) の中で回転も発散も無く、面に平行で、穴のまわりの循環が 2π の界、c_j = 芯の中の円に沿う循環 / 2π。

【エネルギーの形】 磁化した後の磁性体の中の磁界は ∇Γ_j + c_j h で、ΔL_ij = μ0 ∫ χ H_i・(∇Γ_j + c_j h) dV。∇g と h は直交するので

  ΔL_ij = μ0 Σ_b χ_b [∫ ∇g_i・∇Γ_j dV + Q_b c_i c_j]、   Q = ∫h² dV = 2π l ln(ro/ri)

(窓のある mprism では h_k が窓の数だけあり、Q_b c_i c_j は Σ_kl Q_kl c_ki c_lj になる。h_k と Q は prism.c)

残りは表面の作用素で書ける。V = 単層 (∬σσ'G)、S = 内部の Dirichlet → Neumann (対称で半正定値、定数だけが核)、N = S の逆 (総和 0 の
面密度の上) とすると、σ = ∂Γ/∂n について  Γ = g - V χσ、Γ = Nσ なので、τ = χσ (磁荷) を未知数にして

  (N/χ + V) τ_j = g_j - 定数、  Στ = 0 (物体ごと)、     ΔL_ij = μ0 g_i・(N/χ + V)^-1 g_j         ... (A)

【離散化】 τ はパネルで一定、Γ と g は頂点の値の 1 次式 (四角形は頂点の平均を中心に置いて 4 個の三角形に分ける)。φ_a = 頂点 a の基底、
P_ia = ∫_i φ_a、K = 二重層、curl φ = n x ∇φ とすると、Galerkin の行列は

  W_ab = ∬ G curlφ_a・curlφ_b'、  B = P/2 + K、  S = W + B^T V^-1 B、  N = P S^-1 P^T、  g = P S^-1 r、  r_a = ∫ φ_a n・H dS = ∫ curlφ_a・A dS/μ0

【対称・受動 (半正定値) であること】 分割の粗さや求積の誤差によらず、次から厳密に従う。
  - V は対称にして Cholesky 分解するので、分解できれば正定値。S = W + (L^-1 B)^T (L^-1 B) も分解できることを確かめる。N = (Ls^-1 P^T)^T (Ls^-1 P^T) ≥ 0
  - χ = μ'(1 - j tanδ) - 1 なので 1/χ の実部も虚部も 0 以上。M = V + Σ N_b/χ_b = Mr + j Mi で Mr > 0、Mi ≥ 0 (どちらも対称)。
    合同変換で Mr = I、Mi = diag(m ≥ 0) にそろえると、M^-1 の固有値は 1/(1 + j m) = (1 - j m)/(1 + m²)、つまり ΔL' ≥ 0 かつ ΔL'' ≥ 0
  - (A) は F^T M^-1 F の形で、実の χ なら |L^-1 g|² の Gram 行列。Στ = 0 は直交変換 (Householder) で 1 自由度を落とすだけなので保たれる
  - 環状の芯の項 χ Q c c^T は、c が実の列なので実部・虚部とも半正定値
  (V か S が分解できないほど求積が悪ければ、エラーで止まる)

【精度】 (A) は 2 g・τ - τ・Mτ の最大値なので、誤差は τ の誤差の 2 乗で効き (g の誤差は別 : 狭いすき間は gap_check())、上下の面が近い薄い板・壁でも粗い分割で合う。μr が大きいときは
V だけが残り、反磁界の打ち消しによる桁落ちが無い。角では τ が r^-1/3 で発散するので、mrod の分割は縁に寄せる (rod_pos)。

c_j の線積分は、円と枝の折れ線の対ごとの Gauss の積分 = 平行四辺形を見込む立体角 / 4π で求める。閉じた回路で足すと、
分割によらず厳密にまつわり数になる。μr が大きいほど ΔLp はこの項で決まるので、近似してはいけない。c h は面に垂直な成分を持たないので
(A) には現れない (鎖のようにつながった芯でも、芯ごとの c は導体の電流だけで決まる)。

【地板】 完全導体の鏡像 (partial.c の gp_*) で、表面電流は電流と同じ (符号 s_m と幾何の写し M_m)、磁荷 -div M は s_m det(M_m) = +|s_m| 倍
(どの鏡像も同じ符号)。S と N は磁性体の中の作用素なので鏡像と無関係で、(A) の外側の V と、荷重 r・循環 c だけに鏡像を足す :
V <- Σ_m |s_m| ∬σσ'G(x, M_m x')。s_m は 1 枚・直交・斜めの面では ±1、平行な 2 面では無限級数の求積の重みを含む。
鏡像を足した V は、導体側の空間の磁界のエネルギー (の 2 倍) なので正定値のまま。

端の開いた枝 (電荷が溜まる枝、集中素子で閉じる枝) では rot H_j ≠ 0 (変位電流) なので w が残る。∇g・h と ∫ の意味で直交するので、
捨てた ΔLp も対称で半正定値。w は回路全体で足すと、電流が閉じる分だけ消える (残りは芯の中を通る変位電流の寄与で、準静的な回路では
落としてよい)。c_j は w と直交するように、芯の断面での平均にする。
*/

#include "peec.h"
#include <ctype.h>

#define MS_NB    64             // ブロックの幅 (Cholesky、W の足し込み)
#define MS_THIN  50             // パネルの最も長い辺 / 物体の最も小さい寸法 がこれを超えたら警告する

typedef struct {
	int    nv, nt;                // 頂点と三角形の数 (三角形のパネルは 1 個、四角形は中心のまわりに 4 個)
	int    node[4];               // 頂点の番号 (物体の中)
	double x[5][3], n[3];         // 頂点 (最後は中心) と外向きの単位法線
	double rad, len, area;        // 中心から頂点までの最大の距離、最も長い辺、面積
	double at[4];                 // 三角形の面積
	double cen[4][3];             // 三角形の重心
	double val[4][4];             // 基底 a の三角形 t の重心での値
	double curl[4][4][3];         // 三角形 t の上の n x ∇φ_a
	double grad[4][4][3];
} mpan_t;

typedef struct {
	double key, x[3];             // 頂点と、並べ替えに使うその射影
	int    p, k;
} vert_t;

static double dot(const double *a, const double *b)
{
	return (a[0] * b[0]) + (a[1] * b[1]) + (a[2] * b[2]);
}

static void cross(const double *a, const double *b, double *c)
{
	c[0] = (a[1] * b[2]) - (a[2] * b[1]);
	c[1] = (a[2] * b[0]) - (a[0] * b[2]);
	c[2] = (a[0] * b[1]) - (a[1] * b[0]);
}

// 長さ n の内積 (4 本に分けて足す。順序は固定)
double ddotn(int n, const double *a, const double *b)
{
	double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
	int i = 0;
	for (; i + 3 < n; i += 4) {
		s0 += a[i] * b[i];
		s1 += a[i + 1] * b[i + 1];
		s2 += a[i + 2] * b[i + 2];
		s3 += a[i + 3] * b[i + 3];
	}
	for (; i < n; i++) s0 += a[i] * b[i];
	return (s0 + s1) + (s2 + s3);
}

// L x = b (L は行優先の下三角、x に上書き)
void dfsub(int n, const double *l, double *x)
{
	for (int i = 0; i < n; i++) {
		const double *li = &l[(size_t)i * n];
		x[i] = (x[i] - ddotn(i, li, x)) / li[i];
	}
}

// 対称行列 a (下三角だけを見る) = L L^T。正定値でなければ 1 を返す。行ごとに独立なので、スレッド数によらない
int dchol(int n, double *a)
{
	for (int j0 = 0; j0 < n; j0 += MS_NB) {
		const int j1 = (j0 + MS_NB < n) ? (j0 + MS_NB) : n;
		int i;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
		for (i = j0; i < n; i++) {
			double *ai = &a[(size_t)i * n];
			for (int j = j0; (j < j1) && (j <= i); j++) ai[j] -= ddotn(j0, ai, &a[(size_t)j * n]);
		}
		for (int j = j0; j < j1; j++) {
			double *aj = &a[(size_t)j * n];
			for (int k = j0; k < j; k++) aj[k] = (aj[k] - ddotn(k - j0, &aj[j0], &a[((size_t)k * n) + j0])) / a[((size_t)k * n) + k];
			const double d = aj[j] - ddotn(j - j0, &aj[j0], &aj[j0]);
			if (!(d > 0)) return 1;
			aj[j] = sqrt(d);
		}
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
		for (i = j1; i < n; i++) {
			double *ai = &a[(size_t)i * n];
			for (int k = j0; k < j1; k++) ai[k] = (ai[k] - ddotn(k - j0, &ai[j0], &a[((size_t)k * n) + j0])) / a[((size_t)k * n) + k];
		}
	}
	return 0;
}

static int cmp_vert(const void *a, const void *b)
{
	const vert_t *s = (const vert_t *)a, *t = (const vert_t *)b;
	if (s->key != t->key) return (s->key < t->key) ? -1 : 1;
	return (s->p != t->p) ? ((s->p < t->p) ? -1 : 1) : (s->k - t->k);
}

// 物体 1 個のパネル pan[0 .. n) の頂点に、同じ点が同じ番号になるように番号を付ける。頂点の数を返す (0 = 閉じた面でない)
static int number_nodes(int n, mpan_t *pan, int nh)
{
	int nv = 0, m = 0, nn = 0;
	double size = 0;
	for (int p = 0; p < n; p++) nv += pan[p].nv;
	vert_t *q = (vert_t *)malloc((size_t)nv * sizeof(vert_t));
	if (q == NULL) return 0;
	for (int p = 0; p < n; p++) {
		for (int k = 0; k < pan[p].nv; k++, m++) {
			memcpy(q[m].x, pan[p].x[k], sizeof(q[m].x));
			for (int i = 0; i < 3; i++) size = fmax(size, fabs(q[m].x[i]));
			q[m].key = (0.5773 * q[m].x[0]) + (0.6124 * q[m].x[1]) + (0.5401 * q[m].x[2]);
			q[m].p = p;
			q[m].k = k;
		}
	}
	qsort(q, (size_t)nv, sizeof(vert_t), cmp_vert);
	const double tol = 1e-12 * size;
	for (int i = 0; i < nv; i++) {
		if (q[i].p < 0) continue;
		pan[q[i].p].node[q[i].k] = nn;
		for (int j = i + 1; (j < nv) && (q[j].key - q[i].key <= 2 * tol); j++) {
			if ((q[j].p < 0) || (fabs(q[j].x[0] - q[i].x[0]) > tol) || (fabs(q[j].x[1] - q[i].x[1]) > tol)
			 || (fabs(q[j].x[2] - q[i].x[2]) > tol)) continue;
			pan[q[j].p].node[q[j].k] = nn;
			q[j].p = -1;
		}
		nn++;
	}
	free(q);
	// Euler の式 : 頂点 - 辺 + 面 = 2 - 2 x 穴の数
	return (nn - (nv / 2) + n == 2 - (2 * nh)) ? nn : 0;
}

static void set_panel(const seg_t *s, mpan_t *p)
{
	memset(p, 0, sizeof(mpan_t));
	p->nv = s->npv;
	p->nt = (s->npv == 3) ? 1 : 4;
	for (int k = 0; k < p->nv; k++) {
		const double *a = &s->pv[3 * k], *b = &s->pv[3 * ((k + 1) % p->nv)];
		double u[3], v[3];
		memcpy(p->x[k], a, sizeof(p->x[k]));
		for (int i = 0; i < 3; i++) {
			u[i] = a[i] - s->papex[i];
			v[i] = b[i] - s->papex[i];
			p->x[p->nv][i] += a[i] / p->nv;
		}
		p->rad = fmax(p->rad, sqrt(dot(u, u)));
		double c[3];
		cross(u, v, c);
		for (int i = 0; i < 3; i++) {
			p->n[i] += c[i];
			u[i] -= v[i];
		}
		p->len = fmax(p->len, sqrt(dot(u, u)));
	}
	const double l = sqrt(dot(p->n, p->n));
	for (int i = 0; i < 3; i++) p->n[i] /= l;
	for (int t = 0; t < p->nt; t++) {
		// 三角形の角 q[0..2] と、基底 a の角での値 w
		const int q[3] = {(p->nt == 1) ? 0 : p->nv, (p->nt == 1) ? 1 : t, (p->nt == 1) ? 2 : ((t + 1) % p->nv)};
		double u[3], v[3], c[3];
		for (int i = 0; i < 3; i++) {
			u[i] = p->x[q[1]][i] - p->x[q[0]][i];
			v[i] = p->x[q[2]][i] - p->x[q[0]][i];
			p->cen[t][i] = (p->x[q[0]][i] + p->x[q[1]][i] + p->x[q[2]][i]) / 3;
		}
		cross(u, v, c);
		p->at[t] = 0.5 * dot(c, p->n);
		p->area += p->at[t];
		for (int a = 0; a < p->nv; a++) {
			for (int k = 0; k < 3; k++) {
				const double w = (q[k] == p->nv) ? (1.0 / p->nv) : ((q[k] == a) ? 1 : 0);
				p->val[t][a] += w / 3;
				for (int i = 0; i < 3; i++) p->curl[t][a][i] += w * (p->x[q[(k + 1) % 3]][i] - p->x[q[(k + 2) % 3]][i]) / (2 * p->at[t]);
			}
			cross(p->curl[t][a], p->n, p->grad[t][a]);
		}
	}
}

/*
点 x から見たパネル s の単層 (三角形ごとの ∫dS/R) と、二重層 (頂点ごとの ∫ φ n'・(x - x')/R³ dS)。平面の三角形の閉形式

I = 辺の ∫dl/R、m = 面内で外向きの辺の法線、h = 面からの高さ、Ω = 立体角とすると
  ∫dS/R = Σ d I - |h Ω|、  ∫ φ h/R³ dS = φ(足) (-Ω) - h ∇φ・Σ I m
self : x は s の上の点 (h = 0、二重層は 0)。hv [3] (NULL 可) には一様な面密度 1 の界 ∫(x - x')/R³ dS = Σ I m - Ω n を足す
*/
static void panel_pot(const mpan_t *s, const double *x, int self, double *v, double *k, double *hv)
{
	double r[5][3], l[5], io[4], ic[4], mo[4][3], mc[4][3], dq[4], dc[4];
	const int nv = s->nv, tri = (s->nt == 1);
	for (int a = 0; a <= nv; a++) {
		for (int i = 0; i < 3; i++) r[a][i] = s->x[a][i] - x[i];
		l[a] = sqrt(dot(r[a], r[a]));
	}
	const double h = self ? 0 : -dot(r[nv], s->n);
	// 外周の辺 a -> a + 1 と、中心 -> a の辺
	for (int e = 0; e < (tri ? nv : (2 * nv)); e++) {
		const int o = (e < nv), a = o ? e : nv, b = o ? ((e + 1) % nv) : (e - nv), q = o ? e : (e - nv);
		double u[3], *m = o ? mo[q] : mc[q];
		for (int i = 0; i < 3; i++) u[i] = r[b][i] - r[a][i];
		const double el = sqrt(dot(u, u)), t = l[a] + l[b];
		cross(u, s->n, m);
		for (int i = 0; i < 3; i++) m[i] /= el;
		*(o ? &io[q] : &ic[q]) = log((t + el) / fmax(t - el, 1e-15 * el));
		*(o ? &dq[q] : &dc[q]) = dot(r[a], m);
	}
	for (int t = 0; t < s->nt; t++) {
		const int a = tri ? 0 : nv, b = tri ? 1 : t, c = tri ? 2 : ((t + 1) % nv);
		double g[3], om = 0;
		if (tri) {
			v[t] = (dq[0] * io[0]) + (dq[1] * io[1]) + (dq[2] * io[2]);
			for (int i = 0; i < 3; i++) g[i] = (io[0] * mo[0][i]) + (io[1] * mo[1][i]) + (io[2] * mo[2][i]);
		}
		else {
			v[t] = (dc[b] * ic[b]) + (dq[t] * io[t]) - (dc[c] * ic[c]);
			for (int i = 0; i < 3; i++) g[i] = (ic[b] * mc[b][i]) + (io[t] * mo[t][i]) - (ic[c] * mc[c][i]);
		}
		if (self) continue;
		double bc[3];
		cross(r[b], r[c], bc);
		om = 2 * atan2(dot(r[a], bc), (l[a] * l[b] * l[c]) + (dot(r[a], r[b]) * l[c]) + (dot(r[b], r[c]) * l[a]) + (dot(r[c], r[a]) * l[b]));
		v[t] -= fabs(h * om);
		for (int i = 0; (hv != NULL) && (i < 3); i++) hv[i] += g[i] - (om * s->n[i]);
		if (k == NULL) continue;
		for (int q = 0; q < nv; q++) {
			// 足での値 = 重心での値 + ∇φ・(x - 重心) (∇φ は面内なので高さは効かない)
			double f = s->val[t][q];
			for (int i = 0; i < 3; i++) f += s->grad[t][q][i] * (x[i] - s->cen[t][i]);
			k[q] -= (om * f) + (h * dot(g, s->grad[t][q]));
		}
	}
}

/*
パネル s の、地板の鏡像 m を o に作る。磁荷の重みを返す (m = 0 は自分自身で 1)

頂点の巻き方は反転するので、panel_pot() の法線は M n の逆向き (det M = -1 のとき)。curl は電流の向きなので、写した上で鏡像の
電流の符号 (±1) を掛ける。返す重み (絶対値) は curl に入っていない
*/
static double image_panel(const peec_t *p, const mpan_t *s, int m, mpan_t *o)
{
	*o = *s;
	if (m == 0) return 1;
	const double sg = gp_sign(p, m), d = (sg < 0) ? -1 : 1;
	for (int k = 0; k <= s->nv; k++) gp_pt(p, m, o->x[k]);
	gp_vec(p, m, o->n);
	for (int i = 0; i < 3; i++) o->n[i] *= d;
	for (int t = 0; t < s->nt; t++) {
		gp_pt(p, m, o->cen[t]);
		for (int a = 0; a < s->nv; a++) {
			gp_vec(p, m, o->curl[t][a]);
			gp_vec(p, m, o->grad[t][a]);
			for (int i = 0; i < 3; i++) o->curl[t][a][i] *= d;
		}
	}
	return fabs(sg);
}

// 三角形の求積点 (重心座標と、和が 1 の重み) : 0 = 1 点、1 = 3 点、2 = 7 点、3 以上 = 三角形を 4 分割した 7 点を (段階 - 2) 回くり返す
int tri_quad(int lv, double (*q)[4])
{
	static const double a1 = 0.470142064105115, a2 = 0.101286507323456, w1 = 0.132394152788506, w2 = 0.125939180544827;
	int n = 1;
	for (int i = 0; i < 3; i++) q[0][i] = 1.0 / 3;
	q[0][3] = 1;
	if (lv == 1) {
		for (n = 0; n < 3; n++) {
			for (int i = 0; i < 3; i++) q[n][i] = (i == n) ? (2.0 / 3) : (1.0 / 6);
			q[n][3] = 1.0 / 3;
		}
	}
	if (lv < 2) return n;
	q[0][3] = 0.225;
	for (int k = 0; k < 6; k++, n++) {
		const double a = (k < 3) ? a1 : a2;
		for (int i = 0; i < 3; i++) q[n][i] = (i == k % 3) ? (1 - (2 * a)) : a;
		q[n][3] = (k < 3) ? w1 : w2;
	}
	for (; lv > 2; lv--) {
		// 角の 3 個 (0 .. 2) と、中央 (3)
		for (int s = 3; s >= 0; s--) {
			for (int k = 0; k < n; k++) {
				double c[4];
				memcpy(c, q[k], sizeof(c));
				double *d = q[(s * n) + k];
				for (int i = 0; i < 3; i++) d[i] = 0.5 * ((s == 3) ? (1 - c[i]) : (c[i] + ((i == s) ? 1 : 0)));
				d[3] = 0.25 * c[3];
			}
		}
		n *= 4;
	}
	return n;
}

// 三角形 t の求積点
static void tri_point(const mpan_t *p, int t, const double *q, double *x)
{
	const int a = (p->nt == 1) ? 0 : p->nv, b = (p->nt == 1) ? 1 : t, c = (p->nt == 1) ? 2 : ((t + 1) % p->nv);
	for (int i = 0; i < 3; i++) x[i] = (q[0] * p->x[a][i]) + (q[1] * p->x[b][i]) + (q[2] * p->x[c][i]);
}

// パネル a の求積の段階 : a の頂点・辺の中点・中心から、パネル b の同じ点までの最短距離で決める
static int quad_level(const mpan_t *a, const mpan_t *b)
{
	double r[3], g = 1e300;
	for (int i = 0; i < 3; i++) r[i] = a->x[a->nv][i] - b->x[b->nv][i];
	const double d = sqrt(dot(r, r)) - b->rad;
	if (d > 13 * a->rad) return 0;
	for (int m = 0; m <= 2 * a->nv; m++) {
		for (int k = 0; k <= 2 * b->nv; k++) {
			for (int i = 0; i < 3; i++) {
				const double p = (m <= a->nv) ? a->x[m][i] : (0.5 * (a->x[m - a->nv - 1][i] + a->x[(m - a->nv) % a->nv][i]));
				const double q = (k <= b->nv) ? b->x[k][i] : (0.5 * (b->x[k - b->nv - 1][i] + b->x[(k - b->nv) % b->nv][i]));
				r[i] = p - q;
			}
			g = fmin(g, sqrt(dot(r, r)));
		}
	}
	g /= a->rad;
	return (g > 12) ? 0 : (g > 4) ? 1 : (g > 1.5) ? 2 : 3;
}

// パネル a と、パネル s の鏡像全部との単層の Galerkin 積分 (rule, nr は tri_quad の表)
static double image_single(const peec_t *p, const mpan_t *a, const mpan_t *s, double (*const rule)[4], const int *nr)
{
	double sum = 0, ca[3] = {0, 0, 0}, cs[3] = {0, 0, 0};
	for (int i = 0; i < 3; i++) {
		for (int t = 0; t < a->nt; t++) ca[i] += a->at[t] * a->cen[t][i] / a->area;
		for (int t = 0; t < s->nt; t++) cs[i] += s->at[t] * s->cen[t][i] / s->area;
	}
	for (int m = 1; m <= gp_nimg(p); m++) {
		double y[3] = {cs[0], cs[1], cs[2]}, r2 = 0, v = 0;
		gp_pt(p, m, y);
		for (int i = 0; i < 3; i++) r2 += (y[i] - ca[i]) * (y[i] - ca[i]);
		const double rm = fmax(a->rad, s->rad);
		// 十分遠い鏡像は重心どうし (残りは四重極 : (rm/r)^2 の程度)
		if (r2 > 900 * rm * rm) {
			sum += fabs(gp_sign(p, m)) * a->area * s->area / (4 * PI * sqrt(r2));
			continue;
		}
		mpan_t e;
		const double w = image_panel(p, s, m, &e);
		const int lv = quad_level(a, &e);
		for (int t = 0; t < a->nt; t++) {
			for (int q = 0; q < nr[lv]; q++) {
				const double *z = rule[(lv * MS_NQ) + q];
				double x[3], vq[4];
				tri_point(a, t, z, x);
				panel_pot(&e, x, 0, vq, NULL, NULL);
				for (int k = 0; k < e.nt; k++) v += a->at[t] * z[3] * vq[k];
			}
		}
		sum += w * v / (4 * PI);
	}
	return sum;
}

// パネル a の求積点での、パネル s の単層の積分 / 4π (鏡像は含まない)
static double pair_single(const mpan_t *a, const mpan_t *s, int self, double (*const rule)[4], const int *nr, int lv)
{
	double sum = 0;
	for (int t = 0; t < a->nt; t++) {
		for (int q = 0; q < nr[lv]; q++) {
			const double *z = rule[(lv * MS_NQ) + q];
			double x[3], vq[4];
			tri_point(a, t, z, x);
			panel_pot(s, x, self, vq, NULL, NULL);
			for (int l = 0; l < s->nt; l++) sum += a->at[t] * z[3] * vq[l];
		}
	}
	return sum / (4 * PI);
}

/*
パネル pan [n] どうしの単層の Galerkin 積分 v [n x n] (鏡像を含む。対称にする)。0 = 正常

lay [n x 3] = パネルの {物体, 層, 1 つ上の層の同じパネルまでの番号の差}。同じ物体の中では層の差だけで値が決まるので、
低い方が 0 層目の組だけを積分し、残りはそれを写す。鏡像の分は層をずらすと変わるので、全部の組で求める
*/
int msurf_vmat(const peec_t *p, int n, const seg_t *pan, const int (*lay)[3], double *v)
{
	mpan_t *e = (mpan_t *)malloc((size_t)n * sizeof(mpan_t));
	double (*rule)[4] = (double (*)[4])malloc((size_t)5 * MS_NQ * sizeof(*rule));
	int nr[5], i;
	if ((e == NULL) || (rule == NULL)) {
		free(e);
		free(rule);
		return 1;
	}
	for (int l = 0; l < 5; l++) nr[l] = tri_quad(l, &rule[l * MS_NQ]);
	for (int k = 0; k < n; k++) set_panel(&pan[k], &e[k]);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4)
#endif
	for (i = 0; i < n; i++) {
		const mpan_t *a = &e[i];
		for (int k = i; k < n; k++) {
			// 遠い組は小さい方の面で 1 回だけ積分し、近い組は両方向の平均を取る
			const mpan_t *s = &e[k];
			if ((lay[i][0] == lay[k][0]) && (lay[i][1] > 0) && (lay[k][1] > 0)) continue;
			const int lv = (i == k) ? 3 : quad_level((s->rad < a->rad) ? s : a, (s->rad < a->rad) ? a : s);
			double x = (s->rad < a->rad) ? pair_single(s, a, i == k, rule, nr, lv) : pair_single(a, s, i == k, rule, nr, lv);
			if ((i != k) && (lv >= 2)) x = 0.5 * (pair_single(a, s, 0, rule, nr, quad_level(a, s)) + pair_single(s, a, 0, rule, nr, quad_level(s, a)));
			v[((size_t)i * n) + k] = x;
		}
	}
	for (int k = 0; k < n; k++) {
		for (int q = k; q < n; q++) {
			const int l = (lay[k][0] == lay[q][0]) ? ((lay[k][1] < lay[q][1]) ? lay[k][1] : lay[q][1]) : 0;
			if (l > 0) v[((size_t)k * n) + q] = v[((size_t)(k - (l * lay[k][2])) * n) + q - (l * lay[q][2])];
		}
	}
	if (gp_nimg(p) > 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4)
#endif
		for (i = 0; i < n; i++) {
			for (int k = i; k < n; k++) v[((size_t)i * n) + k] += 0.5 * (image_single(p, &e[i], &e[k], rule, nr) + image_single(p, &e[k], &e[i], rule, nr));
		}
	}
	for (int k = 0; k < n; k++) {
		for (int q = 0; q < k; q++) v[((size_t)k * n) + q] = v[((size_t)q * n) + k];
	}
	free(e);
	free(rule);
	return 0;
}

/*
枝 s (1 A) の A/μ0 (4π 倍) を、パネル p の三角形ごとに面積分する。枝の側は閉形式
(線分は対数、リボン・多角形は面の単層。体積セルは厚み方向の Gauss の 2 点)。枝の向きは一定なので大きさだけを返す
*/
static void panel_vecpot(const mpan_t *p, const seg_t *s, double (*const rule)[4], const int *nr, double *v)
{
	double c[3], d[3], u[3], g = 0;
	for (int i = 0; i < 3; i++) {
		c[i] = p->x[p->nv][i];
		d[i] = s->x2[i] - s->x1[i];
		u[i] = c[i] - s->x1[i];
	}
	const double f = fmin(1, fmax(0, dot(u, d) / (s->len * s->len)));
	for (int i = 0; i < 3; i++) g += (u[i] - (f * d[i])) * (u[i] - (f * d[i]));
	g = (sqrt(g) - (0.5 * s->wid)) / p->rad;
	const int lv = (g > 13) ? 0 : (g > 5) ? 1 : (g > 2) ? 2 : (g > 1.2) ? 3 : 4;
	const int line = (s->npv <= 0) && (s->wid <= 0), nl = (s->vol && !line) ? 2 : 1;
	double w[3] = {0, 0, 0};
	if (nl == 2) {
		cross(d, s->wv, w);
		const double l = s->thick / (2 * sqrt(3) * sqrt(dot(w, w)));
		for (int i = 0; i < 3; i++) w[i] *= l;
	}
	for (int t = 0; t < p->nt; t++) {
		v[t] = 0;
		for (int q = 0; q < nr[lv]; q++) {
			const double *b = rule[(lv * MS_NQ) + q];
			double x[3], a = 0;
			tri_point(p, t, b, x);
			if (line) {
				double r1 = 0, r2 = 0;
				for (int i = 0; i < 3; i++) {
					r1 += (x[i] - s->x1[i]) * (x[i] - s->x1[i]);
					r2 += (x[i] - s->x2[i]) * (x[i] - s->x2[i]);
				}
				const double r = sqrt(r1) + sqrt(r2);
				a = log((r + s->len) / fmax(r - s->len, 1e-15 * s->len));
			}
			for (int k = 0; !line && (k < nl); k++) {
				double y[3];
				for (int i = 0; i < 3; i++) y[i] = x[i] + ((k ? -1 : 1) * w[i]);
				a += cell_potential(s, y) / (nl * s->wid);
			}
			v[t] += b[3] * a * p->at[t];
		}
	}
}

// 線分 a-b と線分 c-d の Gauss の積分 ∬ (dl x dl')・r/4πr^3 (r = x - x' の張る平行四辺形を原点から見た立体角 / 4π)
static double link_pair(const double *a, const double *b, const double *c, const double *d)
{
	static const double o[3] = {0, 0, 0};
	seg_t q;
	q.npv = 4;
	for (int i = 0; i < 3; i++) {
		q.pv[i] = a[i] - c[i];
		q.pv[3 + i] = b[i] - c[i];
		q.pv[6 + i] = b[i] - d[i];
		q.pv[9 + i] = a[i] - d[i];
		q.papex[i] = 0.5 * (q.pv[i] + q.pv[6 + i]);
	}
	return solid_angle(&q, o) / (4 * PI);
}

// 番号 id の節点のうち x に最も近いものの座標 (無ければ x)。番号は離れた点でも共有できる
static void node_near(const peec_t *p, int id, const double *x, double *y)
{
	double g = -1;
	memcpy(y, x, 3 * sizeof(double));
	for (int i = 0; i < p->ngnode; i++) {
		if (p->gid[i] != id) continue;
		double r[3];
		for (int c = 0; c < 3; c++) r[c] = p->gxyz[(3 * i) + c] - x[c];
		const double h = dot(r, r);
		if ((g >= 0) && (h >= g)) continue;
		g = h;
		memcpy(y, &p->gxyz[3 * i], 3 * sizeof(double));
	}
}

// 枝 s (img > 0 なら地板の鏡像) の折れ線 x : 節点、セルの始点と終点、節点。電流の符号を返す
static double branch_path(const peec_t *p, const seg_t *s, int img, double x[4][3])
{
	node_near(p, s->n1, s->x1, x[0]);
	memcpy(x[1], s->x1, sizeof(x[1]));
	memcpy(x[2], s->x2, sizeof(x[2]));
	node_near(p, s->n2, s->x2, x[3]);
	for (int m = 0; (img > 0) && (m < 4); m++) gp_pt(p, img, x[m]);
	return (img > 0) ? gp_sign(p, img) : 1;
}

// 線分 a-b と折れ線 x の Gauss の積分を sum に足した値
static double link_path(const double *a, const double *b, double x[4][3], double sum)
{
	for (int m = 0; m < 3; m++) {
		if ((m != 1) && (x[m][0] == x[m + 1][0]) && (x[m][1] == x[m + 1][1]) && (x[m][2] == x[m + 1][2])) continue;
		sum += link_pair(a, b, x[m], x[m + 1]);
	}
	return sum;
}

/*
円筒の芯 b の中の、枝 s (img > 0 なら地板の鏡像) による循環 / 2π。芯の断面の 2 x 2 点 (軸方向と ln ρ の Gauss 点。∫h・H dV の求積) を通る円の平均

断面を分けた枝は節点の位置から折れ線でつなぐ (どの枝も同じ節点で閉じるので、和が厳密に整数になる)。
地板に落ちる回路は鏡像の枝とあわせて閉じる
*/
static double circulation(const peec_t *p, const dbody_t *b, const seg_t *s, int img)
{
	double t[3], u[3], w[3], x[4][3], sum = 0;
	const double sg = branch_path(p, s, img, x);
	const double l = rod_frame(b, t, u, w), g = log(b->r / b->ri);
	// 円は面積の等しい多角形で代える (矢高は芯の厚さの 1/10 まで)
	const int n = (int)fmax(24, ceil(PI / sqrt(0.2 * (b->r - b->ri) / b->r)));
	const double sc = sqrt((2 * PI / n) / sin(2 * PI / n));
	for (int q = 0; q < 4; q++) {
		const double z = l * ((q & 1) ? 0.7886751345948129 : 0.2113248654051871);
		const double r = sc * b->ri * exp(g * ((q & 2) ? 0.7886751345948129 : 0.2113248654051871));
		double y[2][3];
		for (int i = 0; i < 3; i++) y[0][i] = b->c1[i] + (z * t[i]) + (r * u[i]);
		for (int k = 1; k <= n; k++) {
			const double a = 2 * PI * (k % n) / n;
			for (int i = 0; i < 3; i++) y[1][i] = b->c1[i] + (z * t[i]) + (r * ((cos(a) * u[i]) + (sin(a) * w[i])));
			sum = link_path(y[0], y[1], x, sum);
			memcpy(y[0], y[1], sizeof(y[0]));
		}
	}
	return -sg * sum / (4 * 2 * PI);           // 軸 t の向きの電流で正 (Gauss の積分は逆の向き)
}

// 多角形の押し出しの窓ごとの循環 / 2π を c[窓 x st] に足す。磁束関数の等高線 (Gauss の 2 点の高さ) を、厚さ方向にも Gauss の 2 点で平均する (prism.c)
static void circ_prism(const peec_t *p, const dbody_t *b, const pharm_t *h, const seg_t *s, int img, int st, double *c)
{
	double x[4][3];
	const double sg = branch_path(p, s, img, x);
	for (int i = 0; i < h->ns; i++) {
		const double *e = &h->seg[4 * i];
		for (int q = 0; q < 2; q++) {
			const double z = b->thick * (q ? 0.7886751345948129 : 0.2113248654051871);
			double y[2][3];
			for (int k = 0; k < 2; k++) {
				for (int m = 0; m < 3; m++) y[k][m] = b->c1[m] + (e[2 * k] * b->ax[0][m]) + (e[(2 * k) + 1] * b->ax[1][m]) + (z * b->ax[2][m]);
			}
			c[(size_t)h->sk[i] * st] -= sg * link_path(y[0], y[1], x, 0) / (4 * 2 * PI);
		}
	}
}

// 多角形の押し出し b の窓のまわりの界 h。hk (NULL 可) にはパネルごとの h x n [窓 x n x 3] を渡す。0 = 正常
static int hole_field(const dbody_t *b, int n, const mpan_t *pan, pharm_t *h, double **hk)
{
	pmesh_t g;
	int ret = prism_mesh(b, &g) || prism_harm(b, &g, h), *own = NULL;
	const int ns = g.nb * prism_nz(b);
	if (!ret && (hk != NULL)) {
		*hk = (double *)malloc((size_t)3 * h->nh * n * sizeof(double));
		own = (int *)malloc((size_t)g.nb * sizeof(int));
		ret = (*hk == NULL) || (own == NULL) || (n != ns + (2 * g.nt));
	}
	if (!ret && (hk != NULL)) {
		// 境界の辺 (点 k とその次) を持つ三角形
		for (int k = 0; k < 3 * g.nt; k++) {
			const int a = g.v[k], c = g.v[((k / 3) * 3) + ((k + 1) % 3)];
			if ((a < g.nb) && (g.next[a] == c)) own[a] = k / 3;
		}
		for (int k = 0; k < h->nh; k++) {
			for (int i = 0; i < n; i++) {
				const double *v = &h->h[2 * (((size_t)k * g.nt) + ((i < ns) ? own[i % g.nb] : ((i - ns) / 2)))];
				double e[3];
				for (int m = 0; m < 3; m++) e[m] = (v[0] * b->ax[0][m]) + (v[1] * b->ax[1][m]);
				cross(e, pan[i].n, &(*hk)[3 * (((size_t)k * n) + i)]);
			}
		}
	}
	free(own);
	prism_mesh_free(&g);
	return ret;
}


/*
物体 1 個 (パネル n 枚、頂点 m 個) の S = W + B^T V^-1 B を分解し、N = P S^-1 P^T を nn [n x n] に、枝ごとの g = P S^-1 r を gl の行 (行の間隔 np) に書く。
どちらもパネルの面積の平方根で割る (正規直交な基底)

qo (NULL 可) には Ls^-1 P^T の転置 [n x m] を渡す (w = Ls とともに、後で場を求めるのに使う)
v0 = 単層 V [np x np] のうち、この物体のブロックの先頭。b = K [n x m]、w = W [m x m]、r = 荷重 [ns x m] (どれも壊す)
戻り値 : 0 = 成功、1 = メモリ不足、2 = 分解できない
*/
static int body_solve(int n, int m, const mpan_t *pan, const double *v0, int np, double *b, double *w, int ns, double *r, double *nn, double *gl, double **qo)
{
	int ret = 1, i;
	double *l = (double *)malloc((size_t)n * n * sizeof(double));
	double *y = (double *)malloc((size_t)m * n * sizeof(double));
	double *q = (double *)calloc((size_t)n * m, sizeof(double));
	double *wt = (double *)calloc((size_t)m, sizeof(double));
	if ((l == NULL) || (y == NULL) || (q == NULL) || (wt == NULL)) goto done;
	ret = 2;
	double ws = 0;
	for (i = 0; i < n; i++) {
		memcpy(&l[(size_t)i * n], &v0[(size_t)i * np], (size_t)n * sizeof(double));
		for (int t = 0; t < pan[i].nt; t++) {
			for (int a = 0; a < pan[i].nv; a++) q[((size_t)i * m) + pan[i].node[a]] += pan[i].val[t][a] * pan[i].at[t];
		}
		for (int a = 0; a < m; a++) wt[a] += q[((size_t)i * m) + a];
		ws += pan[i].area;
	}
	if (dchol(n, l)) goto done;
	// B = P/2 + K。定数は B の核 (閉じた面の立体角の和) なので、求積の点がパネルの対ごとに違う分の端数をならす
	for (i = 0; i < n; i++) {
		double *bi = &b[(size_t)i * m], e = 0;
		for (int a = 0; a < m; a++) {
			bi[a] += 0.5 * q[((size_t)i * m) + a];
			e += bi[a];
		}
		for (int a = 0; a < m; a++) bi[a] -= e * wt[a] / ws;
	}
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (i = 0; i < m; i++) {
		double *yi = &y[(size_t)i * n];
		for (int k = 0; k < n; k++) yi[k] = b[((size_t)k * m) + i];
		dfsub(n, l, yi);
	}
	double tr = 0, w2 = 0;
	for (int a = 0; a < m; a++) {
		tr += w[((size_t)a * m) + a] + ddotn(n, &y[(size_t)a * n], &y[(size_t)a * n]);
		w2 += wt[a] * wt[a];
	}
	// 定数の核は、平均 0 の条件の 2 乗を足して埋める (荷重の和は厳密に 0 なので、解は変わらない)
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (i = 0; i < m; i++) {
		double *wi = &w[(size_t)i * m];
		for (int a = 0; a <= i; a++) wi[a] = (0.5 * (wi[a] + w[((size_t)a * m) + i])) + ddotn(n, &y[(size_t)i * n], &y[(size_t)a * n]) + (tr / w2 * wt[i] * wt[a]);
	}
	if (dchol(m, w)) goto done;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (i = 0; i < n + ns; i++) dfsub(m, w, (i < n) ? &q[(size_t)i * m] : &r[(size_t)(i - n) * m]);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (i = 0; i < n + ns; i++) {
		const double *x = (i < n) ? &q[(size_t)i * m] : &r[(size_t)(i - n) * m];
		double *o = (i < n) ? &nn[(size_t)i * n] : &gl[(size_t)(i - n) * np];
		for (int k = 0; k < n; k++) o[k] = ddotn(m, x, &q[(size_t)k * m]) / (sqrt(pan[k].area) * ((i < n) ? sqrt(pan[i].area) : 1));
	}
	if (qo != NULL) {
		*qo = q;
		q = NULL;
	}
	ret = 0;
done:
	free(l);
	free(y);
	free(q);
	free(wt);
	return ret;
}

// 対称行列 a [np x np] の行と列 p0 .. p0 + n - 1 に H = I - β v v^T を掛ける (v[0] は 1 番目の自由度)
static void reflect(int np, double *a, int p0, int n, const double *v, double beta, double *wk)
{
	int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < np; i++) {
		double *ai = &a[((size_t)i * np) + p0];
		const double s = beta * ddotn(n, ai, v);
		for (int k = 0; k < n; k++) ai[k] -= s * v[k];
	}
	for (int k = 0; k < np; k++) wk[k] = 0;
	for (int j = 0; j < n; j++) {
		const double *aj = &a[(size_t)(p0 + j) * np];
		for (int k = 0; k < np; k++) wk[k] += beta * v[j] * aj[k];
	}
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) {
		double *ai = &a[(size_t)(p0 + i) * np];
		for (int k = 0; k < np; k++) ai[k] -= v[i] * wk[k];
	}
}

/*
棒の端面が別の物体と狭いすき間で向かい合うとき、軸の分割が足りるか (足りなければ 1 を返して止める)

g は物体ごとの面の上で解くので、すき間をはさんだ g の段差に離散化の誤差 δ が残る。向かい合う磁荷の対の剛さは
すき間 s に比例するので、ΔL に δ²/s の余分が出る (軸 1 分割、s = 1e-4 r、μr = 1e6 で 10 倍になった)。
軸の分割が 3 以上かつ 1.5 × 長さ / 半径以上なら、s = 1e-4 r までおおむね 5 % 以内 (実測)。
*/
#define MS_GAP  1e-2                 // 向かい合う端面とみなすすき間 / 外半径
#define MS_GAP0 1e-4                 // これより狭いすき間は扱わない
static int rod_need(const dbody_t *e, double *len)
{
	double l = 0;
	for (int k = 0; k < 3; k++) l += (e->c2[k] - e->c1[k]) * (e->c2[k] - e->c1[k]);
	*len = sqrt(l);
	const double x = *len / e->r;
	return (x <= 0.25) ? 1 : (int)fmax(3, ceil((1.5 * x) - 1e-9));
}

static int gap_check(const peec_t *p, const seg_t *sp, const int *first)
{
	for (int o = 0; o < p->nmbody; o++) {
		const dbody_t *e = &p->mbody[o];
		if (e->kind != DBODY_ROD) continue;
		double l, u[3];
		const int need = rod_need(e, &l);
		for (int k = 0; k < 3; k++) u[k] = (e->c2[k] - e->c1[k]) / l;
		for (int q = 0; q < p->nmbody; q++) {
			const dbody_t *f = &p->mbody[q];
			double gap = 1e300;
			if (q == o) continue;
			for (int i = first[q]; i < first[q + 1]; i++) {
				for (int j = 0; j < sp[i].npv; j++) {
					double d[3], z = 0, a = 0;
					for (int k = 0; k < 3; k++) {
						d[k] = sp[i].pv[(3 * j) + k] - e->c1[k];
						z += d[k] * u[k];
					}
					for (int k = 0; k < 3; k++) a += (d[k] - (z * u[k])) * (d[k] - (z * u[k]));
					a = sqrt(a);
					z = fmax(-z, z - l);
					if ((z > 0) && (a <= e->r * (1 + 1e-9)) && (a >= e->ri * (1 - 1e-9))) gap = fmin(gap, z);
				}
			}
			double lf = 0, c = 0;
			const double rs = fmin(e->r, f->r);
			if (gap >= MS_GAP * rs) continue;
			if (gap < MS_GAP0 * rs) {
				printf("*** mball / mrod / mprism #%d and #%d : the gap %.3g m is too narrow (< 1e-4 x radius); model them as one body\n", o + 1, q + 1, gap);
				return 1;
			}
			// 相手も軸のそろった棒なら、相手の端面も同じ条件
			const int nf = (f->kind == DBODY_ROD) ? rod_need(f, &lf) : 0;
			for (int k = 0; (lf > 0) && (k < 3); k++) c += u[k] * (f->c2[k] - f->c1[k]) / lf;
			const int bad = (e->n[0] < need) ? o : ((fabs(c) > 0.99) && (f->n[0] < nf)) ? q : -1;
			if (bad >= 0) {
				printf("*** mball / mrod / mprism #%d : %d axial divisions are too few for the narrow gap (%.3g m) at its end face; use %d or more\n",
					bad + 1, p->mbody[bad].n[0], gap, (bad == o) ? need : nf);
				return 1;
			}
		}
	}
	return 0;
}

/*
透磁率の分散 (μr が周波数による) : V、N、g、c は形だけで決まるので 1 回だけ作り、周波数ごとに χ_b(f) を入れて (A) を解き直す

- 材料が 1 種類 : V = L L^T、L^-1 N L^-T = Q T Q^T (T = 三重対角) とすると  g_i・(N/χ + V)^-1 g_j = χ y_i・(T + χ I)^-1 y_j、y = Q^T L^-1 g。
  1 周波数は三重対角の連立方程式だけなので、点数を増やしても時間はほとんど変わらない
- 材料が 2 種類以上 : 周波数ごとに N/χ + V を LU 分解する

【受動】 極の和の μ は μ'' ≥ 0 (表は読むときに確かめ、線形補間でも保たれる) なので Im(1/χ) ≥ 0。Lorentz 極の共振より上では μ' < 1 (χ' < 0) になり、M の実部は正定値と限らないが、
M^-1 の虚部 = -M^-H Mi M^-1 は半負定値のままなので ΔL'' ≥ 0 (損失が負にならない) は成り立つ。T + χ I は枢軸選択つきで解く。
*/
struct msurf_t {
	int    nu, nb, one;           // 未知数 (磁荷)、物体の数、1 = 材料が 1 種類
	int    *own;                  // [nu] 未知数の物体の番号
	double *v, *n;                // [nu x nu] 材料が 2 種類以上 : V と N (物体ごとのブロック対角)
	double *td, *te;              // [nu] 材料が 1 種類 : T の対角と副対角 (te[k] = T(k, k + 1))
	double *g, *c;                // [ns x nu] g (材料が 1 種類なら y)、[nh x ns] 循環 (nh = 全物体の穴の数)
	int    *h0;                   // [nb + 1] 物体の最初の穴の番号
	double *qh, *qi;              // [nh x nh] Q とその逆 (物体ごとのブロック対角)
	d_complex_t *lp0;             // [ns x ns] 磁性体が無いときの Lp
	d_complex_t *lu, *gam;        // 作業域 (gam [ns x nu] = (N/χ + V)^-1 g。材料が 1 種類なら y と同じ基底)
	int    *piv;
	double *vol;                  // [nb] パネルで囲んだ体積
	int    done;                  // μr が一定で、もう p->lp に足した
	d_complex_t *chi;             // [nb] 最後に解いた周波数の χ
	// 場の計算 (msurf_field() のときだけ)
	int    np, nvt;               // パネルと頂点の数 (全物体)
	int    *first, *nv0;          // [nb + 1] 物体の最初のパネルと頂点
	mpan_t *pan;
	double *hs, *beta;            // [np]、[nb] 磁荷の総和を落とす Householder
	double **hk;                  // [nb] 多角形の押し出しの h x n [穴 x パネル x 3] (NULL = 円筒か穴が無い)
	double **ls, **qs;            // 物体ごとの Ls [m x m] と Ls^-1 P^T (パネルごとの行 [n x m])
};

void msurf_free(struct msurf_t *m)
{
	if (m == NULL) return;
	free(m->own);
	free(m->v);
	free(m->n);
	free(m->td);
	free(m->te);
	free(m->g);
	free(m->c);
	free(m->qh);
	free(m->qi);
	free(m->h0);
	free(m->lp0);
	free(m->lu);
	free(m->gam);
	free(m->piv);
	free(m->chi);
	free(m->vol);
	free(m->first);
	free(m->nv0);
	free(m->pan);
	free(m->hs);
	free(m->beta);
	for (int o = 0; o < m->nb; o++) {
		if (m->ls != NULL) free(m->ls[o]);
		if (m->qs != NULL) free(m->qs[o]);
		if (m->hk != NULL) free(m->hk[o]);
	}
	free(m->hk);
	free(m->ls);
	free(m->qs);
	free(m);
}

/*
透磁率の表 : 1 行に f μ' μ'' (区切りは空白・タブ・コンマ・セミコロン)。'#' '!' '%' から後ろは注釈、最初のデータより前の、
英字・漢字などで始まる行は見出しとして読み飛ばす。f は正で増加、μ'' は 0 以上。0 = 正常、1 = 誤り (msg に理由)
*/
int mu_table_read(dbody_t *b, const char *fn, double unit, char *msg, size_t nmsg)
{
	char line[1024];
	int cap = 0, no = 0, bad = 0;
	FILE *fp = fopen(fn, "r");
	if (fp == NULL) {
		snprintf(msg, nmsg, "cannot open %s", fn);
		return 1;
	}
	while (!bad && (fgets(line, sizeof(line), fp) != NULL)) {
		char *tok[4];
		double v[3];
		const char *why = NULL;
		no++;
		if ((strchr(line, '\n') == NULL) && !feof(fp)) why = "the line is too long";
		char *s = ((no == 1) && !strncmp(line, "\xEF\xBB\xBF", 3)) ? &line[3] : line;     // UTF-8 の BOM
		s[strcspn(s, "#!%")] = '\0';
		const int nt = tokenize(s, " \t,;\r\n", tok, 4);
		if ((why == NULL) && (nt == 0)) continue;
		if ((why == NULL) && (b->nt == 0)) {
			// 見出し : 英字か英数字以外の文字 (漢字など) で始まる。書き損じた数値は見出しとみなさない
			const unsigned char h = (unsigned char)((tok[0][0] == '"') ? tok[0][1] : tok[0][0]);
			if (isalpha(h) || (h >= 0x80)) continue;
		}
		if ((why == NULL) && (nt != 3)) why = "three columns (f, mu', mu'') are required";
		for (int k = 0; (why == NULL) && (k < 3); k++) {
			if (!str_real(tok[k], &v[k])) why = "not a finite number";
		}
		if (why == NULL) {
			v[0] *= unit;
			if (!(v[0] > 0) || ((b->nt > 0) && (v[0] <= b->tab[3 * (b->nt - 1)]))) why = "frequencies must be positive and increasing";
			else if (v[2] < 0) why = "mu'' must not be negative (loss is positive)";
			else if ((fabs(v[1]) > 1e6) || (v[2] > 1e6)) why = "|mu'| and mu'' must not exceed 1e6";
		}
		if ((why == NULL) && (b->nt == cap)) {
			cap = (cap > 0) ? (2 * cap) : 64;
			double *q = (double *)realloc(b->tab, (size_t)3 * cap * sizeof(double));
			if (q == NULL) why = "memory allocation error";
			else b->tab = q;
		}
		if (why != NULL) {
			snprintf(msg, nmsg, "%s, line %d : %s", fn, no, why);
			bad = 1;
			break;
		}
		memcpy(&b->tab[3 * b->nt], v, sizeof(v));
		b->nt++;
	}
	fclose(fp);
	if (!bad && (b->nt == 0)) {
		snprintf(msg, nmsg, "%s has no data", fn);
		bad = 1;
	}
	return bad;
}

// 周波数 f の複素比透磁率。表は log f についての線形補間 (範囲の外は入力検査で拒否。丸めの分だけ端の値にする)
static d_complex_t mu_small(const dbody_t *b, double f)
{
	if (b->nt <= 0) return diel_eps(&b->mat, f);
	int lo = 0, hi = b->nt - 1;
	const double *t = b->tab;
	if (f <= t[0]) hi = 0;
	if (f >= t[3 * hi]) return d_complex(t[(3 * hi) + 1], -t[(3 * hi) + 2]);
	while (hi - lo > 1) {
		const int k = (lo + hi) / 2;
		if (t[3 * k] <= f) lo = k;
		else hi = k;
	}
	const double *a = &t[3 * lo], *c = &t[3 * hi];
	const double x = log(f / a[0]) / log(c[0] / a[0]);
	return d_complex(a[1] + (x * (c[1] - a[1])), -(a[2] + (x * (c[2] - a[2]))));
}

// 直流重畳 (sat.c) があれば、動作点の微分透磁率に合わせて縮める
d_complex_t msurf_mu(const dbody_t *b, double f)
{
	const d_complex_t mu = mu_small(b, f);
	if (b->satk <= 0) return mu;
	return d_complex(1 + (b->satk * (mu.r - 1)), b->satk * mu.i);
}

// 低い周波数での比透磁率の実部 (表は最初の点)
double msurf_mu0(const dbody_t *b)
{
	return (b->nt > 0) ? b->tab[1] : b->mat.epsr;
}

// 磁性体のどれかが分散を持つ
static int has_disp(const peec_t *p)
{
	for (int o = 0; o < p->nmbody; o++) {
		if ((p->mbody[o].mat.npole > 0) || (p->mbody[o].nt > 0)) return 1;
	}
	return 0;
}

// p->lp に足すのを後に回すか (分散か、直流重畳がある)
int msurf_disp(const peec_t *p)
{
	return has_disp(p) || (p->ndc > 0);
}

// 磁性体のまわりの場 (平面波・遠方界・近傍界) を求めるか
int msurf_field(const peec_t *p)
{
	return (p->nmbody > 0) && ((p->npw > 0) || (p->ffnth > 0) || (p->nnf > 0) || (p->ncf > 0));
}

static int same_mat(const dbody_t *ba, const dbody_t *bb)
{
	const diel_t *a = &ba->mat, *b = &bb->mat;
	if (ba->nt != bb->nt) return 0;
	if (ba->nt > 0) return memcmp(ba->tab, bb->tab, (size_t)3 * ba->nt * sizeof(double)) == 0;
	if ((a->epsr != b->epsr) || (a->tand != b->tand) || (a->npole != b->npole)) return 0;
	if ((a->npole > 0) && (a->epsinf != b->epsinf)) return 0;
	for (int k = 0; k < a->npole; k++) {
		if ((a->pkind[k] != b->pkind[k]) || (a->pf[k] != b->pf[k]) || (a->pde[k] != b->pde[k]) || (a->pg[k] != b->pg[k])) return 0;
	}
	return 1;
}

// 円に沿う界 h のエネルギー Q = 2π l ln(ro/ri)。中実なら 0
static double hole_q(const dbody_t *e)
{
	double l = 0;
	if (e->ri <= 0) return 0;
	for (int k = 0; k < 3; k++) l += (e->c2[k] - e->c1[k]) * (e->c2[k] - e->c1[k]);
	return 2 * PI * sqrt(l) * log(e->r / e->ri);
}

// 円筒の体積
static double hole_vol(const dbody_t *e)
{
	double l = 0;
	for (int k = 0; k < 3; k++) l += (e->c2[k] - e->c1[k]) * (e->c2[k] - e->c1[k]);
	return PI * sqrt(l) * ((e->r * e->r) - (e->ri * e->ri));
}

static int body_holes(const dbody_t *b)
{
	return (b->kind == DBODY_PRISM) ? b->nhole : (b->ri > 0) ? 1 : 0;
}

// Lp = lp0 + μ0 (g・τ + Σ χ Q c c)。gam = NULL なら g の内積 (実の χ、g は L^-1 g)。st は g の行の間隔
static void lp_add(peec_t *p, const d_complex_t *lp0, int nu, int st, const double *g, const d_complex_t *gam, const double *c, const int *h0, const double *qh, const d_complex_t *chi)
{
	const int ns = p->nseg, nb = p->nmbody;
	int j;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (j = 0; j < ns; j++) {
		const double *gj = &g[(size_t)j * st];
		for (int q = 0; q <= j; q++) {
			const double *gq = &g[(size_t)q * st];
			d_complex_t s = d_complex(0, 0);
			if (gam == NULL) s.r = ddotn(nu, gj, gq);
			for (int k = 0; (gam != NULL) && (k < nu); k++) {
				s = d_add(s, d_rmul(0.5, d_add(d_rmul(gj[k], gam[((size_t)q * nu) + k]), d_rmul(gq[k], gam[((size_t)j * nu) + k]))));
			}
			for (int o = 0; o < nb; o++) {
				for (int k = h0[o]; k < h0[o + 1]; k++) {
					for (int l = h0[o]; l < h0[o + 1]; l++) s = d_add(s, d_rmul(qh[((size_t)k * h0[nb]) + l] * c[((size_t)k * ns) + j] * c[((size_t)l * ns) + q], chi[o]));
				}
			}
			p->lp[((size_t)j * ns) + q] = d_add(lp0[((size_t)j * ns) + q], d_rmul(MU0, s));
			if (q != j) p->lp[((size_t)q * ns) + j] = p->lp[((size_t)j * ns) + q];
		}
	}
}

// 行 a の k + 1 番目以降を消す反射 I - β u u^T を u に作る。副対角の値を e に返す。β = 0 なら反射なし
static double house(int n, const double *a, int k, double *u, double *e)
{
	const int m = n - k - 1;
	double s = 0;
	for (int q = 0; q < m; q++) {
		u[q] = a[((size_t)k * n) + k + 1 + q];
		if (q > 0) s = fmax(s, fabs(u[q]));
	}
	*e = u[0];
	if (s == 0) return 0;
	s = fmax(s, fabs(u[0]));
	for (int q = 0; q < m; q++) u[q] /= s;
	const double al = (u[0] > 0) ? -sqrt(ddotn(m, u, u)) : sqrt(ddotn(m, u, u));
	const double be = 1 / (al * (al - u[0]));
	*e = al * s;
	u[0] -= al;
	return be;
}

// 対称行列 a [n x n] = Q T Q^T (Householder)。反射の元の行は a に残る (house() で作り直せる)。T の対角 d と副対角 e、g の各行 (間隔 st) に Q^T を掛ける。wk [2 n]
static void tridiag(int n, double *a, double *d, double *e, int ns, double *g, int st, double *wk)
{
	double *u = wk, *w = &wk[n];
	int i;
	for (int k = 0; k < n - 1; k++) {
		const int m = n - k - 1;
		d[k] = a[((size_t)k * n) + k];
		const double be = house(n, a, k, u, &e[k]);
		if (be == 0) continue;
		// A <- H A H、H = I - β u u^T : w = β A u - (β²/2)(u・A u) u、A -= u w^T + w u^T
#ifdef _OPENMP
#pragma omp parallel for if (m > 128)
#endif
		for (i = 0; i < m; i++) w[i] = be * ddotn(m, &a[((size_t)(k + 1 + i) * n) + k + 1], u);
		const double t = 0.5 * be * ddotn(m, u, w);
		for (int q = 0; q < m; q++) w[q] -= t * u[q];
#ifdef _OPENMP
#pragma omp parallel for if (m > 128)
#endif
		for (i = 0; i < m; i++) {
			double *ai = &a[((size_t)(k + 1 + i) * n) + k + 1];
			const double ui = u[i], wi = w[i];
			for (int q = 0; q < m; q++) ai[q] -= (ui * w[q]) + (wi * u[q]);
		}
#ifdef _OPENMP
#pragma omp parallel for if (((double)m * ns) > 16384)
#endif
		for (i = 0; i < ns; i++) {
			double *gi = &g[((size_t)i * st) + k + 1];
			const double x = be * ddotn(m, gi, u);
			for (int q = 0; q < m; q++) gi[q] -= x * u[q];
		}
	}
	d[n - 1] = a[((size_t)n * n) - 1];
	e[n - 1] = 0;
}

/*
(T + χ I) x = y を全部の枝について解く (枢軸選択つきの三重対角 LU)。f [4 n] : 対角の逆数、上の副対角 2 本、乗数。sw [n] : 行の交換
0 = 正常、1 = 特異
*/
static int tri_solve(int n, const double *d, const double *e, d_complex_t chi, int ns, const double *y, d_complex_t *x, d_complex_t *f, int *sw)
{
	d_complex_t *di = f, *u1 = &f[n], *u2 = &f[2 * n], *ml = &f[3 * n];
	d_complex_t a = d_complex(d[0] + chi.r, chi.i), b = d_complex(e[0], 0);     // 消去の途中の行 k : a x_k + b x_k+1
	int j;
	for (int k = 0; k < n; k++) {
		u2[k] = d_complex(0, 0);
		sw[k] = 0;
		if (k < n - 1) {
			const d_complex_t c = d_complex(e[k], 0), a1 = d_complex(d[k + 1] + chi.r, chi.i), b1 = d_complex((k < n - 2) ? e[k + 1] : 0, 0);
			if (fabs(c.r) > d_abs(a)) {
				// 行 k と k + 1 を交換
				sw[k] = 1;
				ml[k] = d_div(a, c);
				di[k] = d_inv(c);
				u1[k] = a1;
				u2[k] = b1;
				a = d_sub(b, d_mul(ml[k], a1));
				b = d_rmul(-1, d_mul(ml[k], b1));
				continue;
			}
			if (!(d_abs(a) > 0)) return 1;
			ml[k] = d_div(c, a);
			di[k] = d_inv(a);
			u1[k] = b;
			a = d_sub(a1, d_mul(ml[k], b));
			b = b1;
			continue;
		}
		if (!(d_abs(a) > 0)) return 1;
		di[k] = d_inv(a);
		u1[k] = d_complex(0, 0);
	}
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (j = 0; j < ns; j++) {
		const double *yj = &y[(size_t)j * n];
		d_complex_t *xj = &x[(size_t)j * n];
		for (int k = 0; k < n; k++) xj[k] = d_complex(yj[k], 0);
		for (int k = 0; k < n - 1; k++) {
			if (sw[k]) {
				const d_complex_t t = xj[k];
				xj[k] = xj[k + 1];
				xj[k + 1] = t;
			}
			xj[k + 1] = d_sub(xj[k + 1], d_mul(ml[k], xj[k]));
		}
		for (int k = n - 1; k >= 0; k--) {
			d_complex_t s = xj[k];
			if (k < n - 1) s = d_sub(s, d_mul(u1[k], xj[k + 1]));
			if (k < n - 2) s = d_sub(s, d_mul(u2[k], xj[k + 2]));
			xj[k] = d_mul(s, di[k]);
		}
	}
	return 0;
}

// 動作点が変わった : 分散が無くても、次の msurf_freq() で p->lp を作り直す
void msurf_reset(peec_t *p)
{
	if (p->msf != NULL) p->msf->done = 0;
}

// m->chi [nb] での表面の行列を解く : m->gam <- (N/χ + V)^-1 g。0 = 正常
static int chi_solve(const peec_t *p, struct msurf_t *m)
{
	const int nu = m->nu, ns = p->nseg;
	int j, bad = 0;
	const d_complex_t *chi = m->chi;
	if (m->one) {
		// g・(N/χ + V)^-1 g = χ y・(T + χ I)^-1 y
		bad = tri_solve(nu, m->td, m->te, chi[0], ns, m->g, m->gam, m->lu, m->piv);
		for (size_t k = 0; !bad && (k < (size_t)ns * nu); k++) m->gam[k] = d_mul(chi[0], m->gam[k]);
	}
	else {
		for (int k = 0; k < nu; k++) {
			const d_complex_t xi = d_inv(chi[m->own[k]]);
			for (int q = 0; q < nu; q++) {
				const size_t z = ((size_t)k * nu) + q;
				m->lu[z] = d_complex(m->v[z] + (xi.r * m->n[z]), xi.i * m->n[z]);
			}
		}
		bad = lu_decomp(nu, m->lu, m->piv) >= 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if (!bad)
#endif
		for (j = 0; j < ns; j++) {
			d_complex_t *x = &m->gam[(size_t)j * nu];
			if (bad) continue;
			for (int k = 0; k < nu; k++) x[k] = d_complex(m->g[((size_t)j * nu) + k], 0);
			lu_solve(nu, m->lu, m->piv, x);
		}
	}
	return bad;
}

// 分散を持つ磁性体 : 周波数 f の p->lp を作る
int msurf_freq(peec_t *p, double f)
{
	struct msurf_t *m = p->msf;
	if (p->vsf != NULL) return satv_freq(p, f);
	const int nu = m->nu;
	d_complex_t *chi = m->chi;
	if (m->done) return 0;
	for (int o = 0; o < m->nb; o++) {
		chi[o] = msurf_mu(&p->mbody[o], f);
		chi[o].r -= 1;
		// 高い周波数で μr -> 1 : 1/χ があふれないように (この χ の ΔLp は丸めより小さい)
		if (d_abs(chi[o]) < 1e-12) chi[o] = d_complex(1e-12, 0);
	}
	const int bad = chi_solve(p, m);
	if (bad) printf("*** mball / mrod / mprism : the surface matrix is singular at %g Hz\n", f);
	else lp_add(p, m->lp0, nu, nu, m->g, m->gam, m->c, m->h0, m->qh, chi);
	m->done = !has_disp(p);
	return bad;
}

// 枝の直流 cur と、物体ごとの割線の χ = μ_sec - 1 による磁化の状態 x [msurf_nstate()]。小信号の行列を壊すので、この後で msurf_reset() する
int msurf_dc(peec_t *p, const double *cur, const double *chi, d_complex_t *x)
{
	struct msurf_t *m = p->msf;
	d_complex_t *c = (d_complex_t *)malloc(((size_t)p->nseg + 1) * sizeof(d_complex_t));
	if (c == NULL) return 1;
	for (int j = 0; j < p->nseg; j++) c[j] = d_complex(cur[j], 0);
	for (int o = 0; o < m->nb; o++) m->chi[o] = d_complex(fmax(chi[o], 1e-12), 0);
	const int bad = chi_solve(p, m) || msurf_state(p, c, NULL, 0, 0, x);
	free(c);
	return bad;
}

/*
枝の実の電流 cur [ns] と、物体ごとの実の χ (> 0) のときの磁化の状態 t [nu]。荷重 g [nu]、穴の循環 c [nh] と、物体ごとの τ・Nτ/χ² を h2 [nb] に返す
*/
static int dc_state(const peec_t *p, const double *cur, const double *chi, double *g, double *c, d_complex_t *t, double *h2)
{
	struct msurf_t *m = p->msf;
	const int nu = m->nu, ns = p->nseg, nb = m->nb, nh = m->h0[nb];
	int bad;
	for (int k = 0; k < nu; k++) g[k] = 0;
	for (int k = 0; k < nh; k++) c[k] = 0;
	for (int j = 0; j < ns; j++) {
		for (int k = 0; k < nu; k++) g[k] += cur[j] * m->g[((size_t)j * nu) + k];
		for (int k = 0; k < nh; k++) c[k] += cur[j] * m->c[((size_t)k * ns) + j];
	}
	for (int o = 0; o < nb; o++) h2[o] = 0;
	if (m->one) {
		// 物体は 1 個 (disp_setup())。t = χ (T + χ I)^-1 y、τ・Nτ = t・T t。ここでは χ を後で掛ける
		bad = tri_solve(nu, m->td, m->te, d_complex(chi[0], 0), 1, g, t, m->lu, m->piv);
		for (int k = 0; !bad && (k < nu); k++) {
			h2[0] += m->td[k] * t[k].r * t[k].r;
			if (k < nu - 1) h2[0] += 2 * m->te[k] * t[k].r * t[k + 1].r;
		}
		for (int k = 0; !bad && (k < nu); k++) t[k] = d_rmul(chi[0], t[k]);
	}
	else {
		for (int k = 0; k < nu; k++) {
			const double xi = 1 / chi[m->own[k]];
			for (int q = 0; q < nu; q++) {
				const size_t z = ((size_t)k * nu) + q;
				m->lu[z] = d_complex(m->v[z] + (xi * m->n[z]), 0);
			}
			t[k] = d_complex(g[k], 0);
		}
		bad = lu_decomp(nu, m->lu, m->piv) >= 0;
		if (!bad) lu_solve(nu, m->lu, m->piv, t);
		for (int k = 0; !bad && (k < nu); k++) {
			double s = 0;
			for (int q = 0; q < nu; q++) s += m->n[((size_t)k * nu) + q] * t[q].r;
			h2[m->own[k]] += s * t[k].r / (chi[m->own[k]] * chi[m->own[k]]);
		}
	}
	if (bad) printf("%s\n", "*** dcbias : the surface matrix is singular");
	return bad;
}

// 物体 o の穴の循環の界の Σ Q a b
static double hole_form(const struct msurf_t *m, int o, const double *a, const double *b)
{
	const int nh = m->h0[m->nb];
	double s = 0;
	for (int k = m->h0[o]; k < m->h0[o + 1]; k++) {
		for (int l = m->h0[o]; l < m->h0[o + 1]; l++) s += m->qh[((size_t)k * nh) + l] * a[k] * b[l];
	}
	return s;
}

/*
枝の実の電流 cur [ns] と、物体ごとの実の χ (> 0) のときの、物体の中の |H| の実効値 h [nb] (体積平均)。
∫|H|² dV = τ・Nτ/χ² + Σ Q c c (∇Γ と h は直交する)
*/
int msurf_hrms(const peec_t *p, const double *cur, const double *chi, double *h)
{
	struct msurf_t *m = p->msf;
	const int nu = m->nu, nb = m->nb, nh = m->h0[nb];
	double *g = (double *)malloc(((size_t)nu + nh + 1) * sizeof(double)), *c = (g != NULL) ? &g[nu] : NULL;
	d_complex_t *t = (d_complex_t *)malloc((size_t)nu * sizeof(d_complex_t));
	int bad = (g == NULL) || (t == NULL);
	if (bad) printf("%s\n", "*** memory allocation error (dcbias)");
	else bad = dc_state(p, cur, chi, g, c, t, h);
	for (int o = 0; !bad && (o < nb); o++) {
		const dbody_t *b = &p->mbody[o];
		// h の Q は元の形 (円筒) での積分なので、元の形の体積で割る
		const double vh = (b->ri > 0) ? hole_vol(b) : m->vol[o];
		h[o] = sqrt(fmax(h[o], 0) / m->vol[o] + (hole_form(m, o, c, c) / vh));
	}
	free(g);
	free(t);
	return bad;
}

/*
動作点の割線の χ (mbody[].chs) による、磁性体の鎖交磁束 (dcsweep)。枝の直流 cur と c1 [ns] について
  q = {cur・ΔL cur, c1・ΔL cur, c1・ΔL c1} (q[2] は self のときだけ)
ve [nb] = ∫|H|² dV/(|H| の実効値)² (エネルギーの体積。q[0] の χ についての微分が μ0 ve H² になる)
*/
int msurf_dcq(const peec_t *p, const double *cur, const double *c1, int self, double q[3], double *ve)
{
	struct msurf_t *m = p->msf;
	const int nu = m->nu, nb = m->nb, nh = m->h0[nb];
	double *g = (double *)malloc((((size_t)2 * (nu + nh)) + (3 * (size_t)nb) + 1) * sizeof(double));
	d_complex_t *t = (d_complex_t *)malloc((size_t)nu * sizeof(d_complex_t));
	int bad = (g == NULL) || (t == NULL);
	if (bad) {
		printf("%s\n", "*** memory allocation error (dcsweep)");
		free(g);
		free(t);
		return 1;
	}
	double *c = &g[nu], *g1 = &c[nh], *cc = &g1[nu], *chi = &cc[nh], *h2 = &chi[nb], *w = &h2[nb];
	q[0] = q[1] = q[2] = 0;
	for (int o = 0; o < nb; o++) chi[o] = fmax(p->mbody[o].chs, 1e-12);
	// 荷重 g は線形。c1 の状態を先に解き、ΔL の対称性で q[1] も cur の状態から求める
	bad = dc_state(p, c1, chi, g1, cc, t, w);
	if (self) {
		for (int k = 0; k < nu; k++) q[2] += g1[k] * t[k].r;
		for (int o = 0; o < nb; o++) q[2] += chi[o] * hole_form(m, o, cc, cc);
	}
	bad = bad || dc_state(p, cur, chi, g, c, t, h2);
	for (int k = 0; k < nu; k++) {
		q[0] += g[k] * t[k].r;
		q[1] += g1[k] * t[k].r;
	}
	for (int o = 0; o < nb; o++) {
		const double s = hole_form(m, o, c, c), h = p->mbody[o].hdc;
		q[0] += chi[o] * s;
		q[1] += chi[o] * hole_form(m, o, cc, c);
		ve[o] = (h > 0) ? (h2[o] + s) / (h * h) : m->vol[o];
	}
	for (int k = 0; k < 3; k++) q[k] *= MU0;
	free(g);
	free(t);
	return bad;
}

// 磁性体が無いときの Lp [nseg x nseg] (分散か直流重畳があるとき)
const d_complex_t *msurf_lp0(const peec_t *p)
{
	return (p->vsf != NULL) ? satv_lp0(p) : p->msf->lp0;
}

// 分散を持つ磁性体の準備 : v = V、n = N、g (間隔 st)、c、qh はここが引き取る (呼ぶ側は NULL にする)。0 = 正常、1 = メモリ不足、2 = 正定値でない
static int disp_setup(peec_t *p, struct msurf_t *m, int nu, int st, const int *first, double *v, double *nn, double *g, double *c, const int *h0, double *qh)
{
	const int ns = p->nseg, nb = p->nmbody;
	int i, one = 1;
	for (int o = 1; o < nb; o++) one = one && (p->ndc <= 0) && same_mat(&p->mbody[0], &p->mbody[o]);     // 直流重畳では物体ごとに μ が変わる
	m->nu = nu;
	m->one = one;
	m->v = v;
	m->n = nn;
	m->g = g;
	m->c = c;
	m->qh = qh;
	m->chi = (d_complex_t *)malloc((size_t)nb * sizeof(d_complex_t));
	m->own = (int *)malloc((size_t)nu * sizeof(int));
	m->piv = (int *)malloc((size_t)nu * sizeof(int));
	m->h0 = (int *)malloc((size_t)(nb + 1) * sizeof(int));
	m->lp0 = (d_complex_t *)malloc((size_t)ns * ns * sizeof(d_complex_t));
	m->gam = (d_complex_t *)malloc((size_t)ns * nu * sizeof(d_complex_t));
	m->lu = (d_complex_t *)malloc((size_t)(one ? 4 : nu) * nu * sizeof(d_complex_t));
	if ((m->chi == NULL) || (m->own == NULL) || (m->piv == NULL) || (m->h0 == NULL) || (m->lp0 == NULL) || (m->gam == NULL) || (m->lu == NULL)) return 1;
	memcpy(m->h0, h0, (size_t)(nb + 1) * sizeof(int));
	const int nh = h0[nb];
	m->qi = (double *)calloc(((size_t)nh * nh) + 1, sizeof(double));
	if (m->qi == NULL) return 1;
	for (int o = 0; o < nb; o++) {
		// ブロックごとに Cholesky 分解して単位ベクトルを解く : Q^-1 = L^-T L^-1
		const int k0 = h0[o], n = h0[o + 1] - k0;
		double l[PRISM_MAXHOLE * PRISM_MAXHOLE], y[PRISM_MAXHOLE][PRISM_MAXHOLE];
		for (int k = 0; k < n * n; k++) l[k] = qh[((size_t)(k0 + (k / n)) * nh) + k0 + (k % n)];
		if ((n > 0) && dchol(n, l)) return 2;
		for (int k = 0; k < n; k++) {
			for (int q = 0; q < n; q++) y[k][q] = (q == k) ? 1 : 0;
			dfsub(n, l, y[k]);
		}
		for (int k = 0; k < n * n; k++) m->qi[((size_t)(k0 + (k / n)) * nh) + k0 + (k % n)] = ddotn(n, y[k / n], y[k % n]);
	}
	memcpy(m->lp0, p->lp, (size_t)ns * ns * sizeof(d_complex_t));
	for (int o = 0; o < nb; o++) {
		// 物体ごとに 1 自由度を落とした後の番号
		for (int k = first[o] - o; k < first[o + 1] - o - 1; k++) m->own[k] = o;
	}
	for (int k = 1; k < ns; k++) memmove(&g[(size_t)k * nu], &g[(size_t)k * st], (size_t)nu * sizeof(double));
	if (!one) return 0;

	m->td = (double *)malloc((size_t)nu * sizeof(double));
	m->te = (double *)malloc((size_t)nu * sizeof(double));
	double *wk = (double *)malloc((size_t)2 * nu * sizeof(double));
	if ((m->td == NULL) || (m->te == NULL) || (wk == NULL)) {
		free(wk);
		return 1;
	}
	if (dchol(nu, v)) {
		free(wk);
		return 2;
	}
	// n <- L^-1 N L^-T : 行を L で解いて転置、を 2 回 (N は対称)
	for (int t = 0; t < 2; t++) {
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
		for (i = 0; i < nu; i++) dfsub(nu, v, &nn[(size_t)i * nu]);
		for (int k = 0; k < nu; k++) {
			for (int q = 0; q < k; q++) {
				double *a = &nn[((size_t)k * nu) + q], *b = &nn[((size_t)q * nu) + k];
				const double x = *a;
				*a = (t == 0) ? *b : (0.5 * (*a + *b));
				*b = (t == 0) ? x : *a;
			}
		}
	}
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (i = 0; i < ns; i++) dfsub(nu, v, &g[(size_t)i * nu]);
	tridiag(nu, nn, m->td, m->te, ns, g, nu, wk);
	free(wk);
	if (m->pan != NULL) return 0;           // 場の計算 : L (v) と、Q の反射の元 (n の行) を残す
	free(m->v);
	free(m->n);
	m->v = m->n = NULL;
	return 0;
}

// 点 x が、どの地板についても導体側にあるか (面の上も可)
static int gp_inside(const peec_t *p, const double *x)
{
	for (int k = 0; k < p->ngp; k++) {
		const double z = x[p->gpax[k]] - p->gpc[k];
		if ((z < -p->nodetol) || ((k == p->gppair) && (z > p->gpd + p->nodetol))) return 0;
	}
	for (int k = 0; (p->ngimg > 0) && (k < p->ngo); k++) {
		if (dot(p->gon[k], x) < p->gon[k][3] - p->nodetol) return 0;
	}
	return 1;
}

// 磁性体の分を p->lp に足す (分散を持つ物体があるときは準備だけで、周波数ごとに msurf_freq() が足す。
// 場の計算があるときは μr が一定でも同じ経路を使い、最後に 1 回足す)
int msurf_lp(peec_t *p, FILE *fp_log)
{
	const int nb = p->nmbody, ns = p->nseg;
	int ret = 1, lossy = 0, near = 0, nearb = 0, coarse = 0, nr[5];
	const int *first;
	const int fld = msurf_field(p), disp = fld || msurf_disp(p);     // 場の計算 : 磁荷が要るので、一定の μr でも同じ経路を使う
	struct msurf_t *ms = NULL;
	double *v = NULL, *vi = NULL, *vg = NULL, *w = NULL, *b = NULL, *r = NULL, *u = NULL, *nn = NULL, *g = NULL, *c = NULL, *hh = NULL, *qh = NULL;
	int *h0 = NULL;
	pharm_t harm;
	memset(&harm, 0, sizeof(harm));
	double (*rule)[4] = NULL;
	mpan_t *pan = NULL;
	d_complex_t *chi = NULL, *lu = NULL, *gam = NULL;
	int *piv = NULL;
	struct dsurf_t *m = surf_mesh(p, p->mbody, nb, "mball / mrod / mprism");
	if (m == NULL) return 1;
	const seg_t *sp = surf_panels(m, &first);
	const int np = first[nb];

	if (surf_nested(m)) {
		printf("%s\n", "*** mball / mrod / mprism : a body inside another one is not supported");
		goto done;
	}
	// 誘電体ブリックのセルは太いので、導体用の判定 (厚さの分だけ膨らませる) でなく元の形で見る。接するのはよい
	const int ob = fmax(brick_overlap(p, p->mbody, nb), brick_in_prism(p, m));
	if (ob >= 0) {
		printf("*** mball / mrod / mprism #%d overlaps a dielectric brick\n", ob + 1);
		goto done;
	}
	for (int j = 0; j < ns; j++) {
		int nj = 0;
		if (p->seg[j].diel) continue;
		const int o = surf_touch(m, &p->seg[j], -1, &nj);
		if (o >= 0) {
			printf("*** mball / mrod / mprism #%d touches or contains a conductor (segment %d-%d)\n", o + 1, p->seg[j].n1, p->seg[j].n2);
			goto done;
		}
		near += nj;
	}
	for (int o = 0; p->gp && (o < nb); o++) {
		for (int k = first[o]; k < first[o + 1]; k++) {
			for (int q = 0; q < sp[k].npv; q++) {
				if (gp_inside(p, &sp[k].pv[3 * q])) continue;
				printf("*** mball / mrod / mprism #%d reaches behind a ground plane\n", o + 1);
				goto done;
			}
		}
	}
	if (gap_check(p, sp, first)) goto done;
	if (p->satn > 0) {
		// 場所ごとの飽和 : 表面でなく体積を分ける (satv.c)
		ret = satv_setup(p, fp_log);
		goto done;
	}
	pan = (mpan_t *)malloc((size_t)np * sizeof(mpan_t));
	chi = (d_complex_t *)malloc((size_t)nb * sizeof(d_complex_t));
	if ((pan == NULL) || (chi == NULL)) goto nomem;
	for (int o = 0; o < nb; o++) {
		const dbody_t *e = &p->mbody[o];
		int nj = 0;
		double l = 0, dm = e->r, el = 0;
		for (int i = first[o]; i < first[o + 1]; i++) {
			if ((nb > 1) && (nj == 0)) surf_touch(m, &sp[i], o, &nj);
			set_panel(&sp[i], &pan[i]);
			el = fmax(el, pan[i].len);
		}
		nearb += nj;
		if (e->kind == DBODY_ROD) {
			for (int k = 0; k < 3; k++) l += (e->c2[k] - e->c1[k]) * (e->c2[k] - e->c1[k]);
			dm = fmin(sqrt(l), e->r - e->ri);
		}
		// 平均の幅 (細長い断面なら短い方の辺) = 2 x 面積 / 周長
		if (e->kind == DBODY_PRISM) dm = fmin(e->thick, prism_width(e));
		// 端面の間に 1 枚だけの棒は、薄い円板でなければ 1 〜 2 割小さく出る
		const int one = (e->kind == DBODY_ROD) && (e->n[0] == 1) && (l > 0.0625 * e->r * e->r);
		// 断面の幅より長いパネルでは、狭いすき間をはさむ g の段差が粗すぎる (幅 = 辺長の角棒で、すき間 1e-4 倍のとき 5 割大きい)
		const int wide = (e->kind == DBODY_PRISM) && (e->h > prism_width(e) * (1 + 1e-9));
		if ((el > 1.5 * e->r) || (el > MS_THIN * dm) || one || wide) coarse++;
		chi[o] = d_complex(e->mat.epsr - 1, -e->mat.epsr * e->mat.tand);
		if (disp || (e->mat.tand > 0)) lossy = 1;
	}
	for (int k = 0; k < 3; k++) {
		static const char *const fmt[3] = {
			"*** warning : mball / mrod / mprism : %d conductor cells are closer to a surface than the panels resolve (refine the divisions to about the distance)",
			"*** warning : mball / mrod / mprism : %d bodies are closer to each other than the panels resolve (refine the divisions to about the gap)",
			"*** warning : mball / mrod / mprism : %d bodies have panels much longer than the body is wide or thick, or one axial division only (refine the longest divisions)"};
		const int cnt = (k == 0) ? near : (k == 1) ? nearb : coarse;
		char str[BUFSIZ];
		if (cnt == 0) continue;
		snprintf(str, sizeof(str), fmt[k], cnt);
		printf("%s\n", str);
		fprintf(fp_log, "%s\n", str);
	}

	rule = (double (*)[4])malloc((size_t)5 * MS_NQ * sizeof(*rule));
	v = (double *)malloc((size_t)np * np * sizeof(double));
	vi = lossy ? (double *)calloc((size_t)np * np, sizeof(double)) : NULL;
	g = (double *)malloc((size_t)ns * np * sizeof(double));
	h0 = (int *)calloc((size_t)nb + 1, sizeof(int));
	if (h0 == NULL) goto nomem;
	for (int o = 0; o < nb; o++) h0[o + 1] = h0[o] + body_holes(&p->mbody[o]);
	const int nh = h0[nb];
	c = (double *)calloc(((size_t)nh * ns) + 1, sizeof(double));
	qh = (double *)calloc(((size_t)nh * nh) + 1, sizeof(double));
	hh = (double *)malloc((size_t)2 * np * sizeof(double));
	vg = p->gp ? (double *)malloc((size_t)np * np * sizeof(double)) : NULL;
	if ((rule == NULL) || (v == NULL) || (lossy && (vi == NULL)) || (p->gp && (vg == NULL)) || (g == NULL) || (c == NULL) || (qh == NULL) || (hh == NULL)) goto nomem;
	for (int k = 0; k < 5; k++) nr[k] = tri_quad(k, &rule[k * MS_NQ]);

	if (disp) {
		p->msf = ms = (struct msurf_t *)calloc(1, sizeof(struct msurf_t));
		if (ms == NULL) goto nomem;
		ms->nb = nb;
		ms->np = np;
	}
	if (fld) {
		ms->first = (int *)malloc((size_t)(nb + 1) * sizeof(int));
		ms->nv0 = (int *)calloc((size_t)nb + 1, sizeof(int));
		ms->hs = (double *)malloc((size_t)np * sizeof(double));
		ms->beta = (double *)malloc((size_t)nb * sizeof(double));
		ms->hk = (double **)calloc((size_t)nb, sizeof(double *));
		ms->ls = (double **)calloc((size_t)nb, sizeof(double *));
		ms->qs = (double **)calloc((size_t)nb, sizeof(double *));
		if ((ms->first == NULL) || (ms->nv0 == NULL) || (ms->hs == NULL) || (ms->beta == NULL) || (ms->hk == NULL) || (ms->ls == NULL) || (ms->qs == NULL)) goto nomem;
		memcpy(ms->first, first, (size_t)(nb + 1) * sizeof(int));
	}

	int i, j;
	for (int o = 0; o < nb; o++) {
		const int p0 = first[o], n = first[o + 1] - p0, nd = number_nodes(n, &pan[p0], h0[o + 1] - h0[o]);
		if (nd == 0) {
			printf("%s\n", "*** mball / mrod / mprism : the surface mesh is not closed");
			goto done;
		}
		// 穴のまわりの循環の界
		if (p->mbody[o].kind != DBODY_PRISM) {
			if (h0[o + 1] > h0[o]) qh[((size_t)h0[o] * nh) + h0[o]] = hole_q(&p->mbody[o]);
		}
		else if (h0[o + 1] > h0[o]) {
			const int er = hole_field(&p->mbody[o], n, &pan[p0], &harm, fld ? &ms->hk[o] : NULL);
			if (er) {
				printf("*** mprism (body #%d) : the field around the holes cannot be solved\n", o + 1);
				goto done;
			}
			for (int k = 0; k < harm.nh; k++) {
				for (int l = 0; l < harm.nh; l++) qh[((size_t)(h0[o] + k) * nh) + h0[o] + l] = harm.q[(k * harm.nh) + l];
			}
		}
		b = (double *)calloc((size_t)n * nd, sizeof(double));
		w = (double *)calloc((size_t)nd * nd, sizeof(double));
		r = (double *)calloc((size_t)ns * nd, sizeof(double));
		u = (double *)malloc((size_t)MS_NB * 4 * nd * sizeof(double));
		nn = (double *)malloc((size_t)n * n * sizeof(double));
		if ((b == NULL) || (w == NULL) || (r == NULL) || (u == NULL) || (nn == NULL)) goto nomem;

		// 単層 V の行 (全物体)、二重層 K の行、W の行の寄与 (頂点を共有する行は、後で順に足す)
		for (int i0 = p0; i0 < p0 + n; i0 += MS_NB) {
			const int i1 = (i0 + MS_NB < p0 + n) ? (i0 + MS_NB) : (p0 + n);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
			for (i = i0; i < i1; i++) {
				const mpan_t *a = &pan[i];
				double *ui = &u[(size_t)(i - i0) * 4 * nd], *bi = &b[(size_t)(i - p0) * nd];
				memset(ui, 0, (size_t)4 * nd * sizeof(double));
				for (int k = 0; k < np; k++) {
					const mpan_t *s = &pan[k];
					const int own = (k >= p0) && (k < p0 + n), lv = quad_level(a, s);
					double sum = 0;
					for (int t = 0; t < a->nt; t++) {
						double vt[4] = {0, 0, 0, 0}, kt[4] = {0, 0, 0, 0};
						for (int q = 0; q < nr[lv]; q++) {
							const double *z = rule[(lv * MS_NQ) + q];
							double x[3], vq[4], kq[4] = {0, 0, 0, 0};
							tri_point(a, t, z, x);
							panel_pot(s, x, i == k, vq, own ? kq : NULL, NULL);
							for (int e = 0; e < s->nt; e++) vt[e] += z[3] * vq[e];
							for (int e = 0; e < s->nv; e++) kt[e] += z[3] * kq[e];
						}
						const double f = a->at[t] / (4 * PI);
						for (int e = 0; e < s->nt; e++) sum += f * vt[e];
						for (int e = 0; own && (e < s->nv); e++) {
							double y[3] = {0, 0, 0};
							bi[s->node[e]] += f * kt[e];
							for (int d = 0; d < s->nt; d++) {
								for (int q = 0; q < 3; q++) y[q] += f * vt[d] * s->curl[d][e][q];
							}
							for (int q = 0; q < a->nv; q++) ui[((size_t)q * nd) + s->node[e]] += dot(y, a->curl[t][q]);
						}
					}
					v[((size_t)i * np) + k] = sum;
					if (vg != NULL) vg[((size_t)i * np) + k] = image_single(p, a, s, rule, nr);
				}
			}
			for (int k = i0; k < i1; k++) {
				for (int q = 0; q < pan[k].nv; q++) {
					double *wa = &w[(size_t)pan[k].node[q] * nd];
					const double *uk = &u[((size_t)((k - i0) * 4) + q) * nd];
					for (int e = 0; e < nd; e++) wa[e] += uk[e];
				}
			}
		}
		for (int k = p0; k < p0 + n; k++) {
			for (int q = p0; q < k; q++) v[((size_t)k * np) + q] = v[((size_t)q * np) + k] = 0.5 * (v[((size_t)k * np) + q] + v[((size_t)q * np) + k]);
		}

		// 荷重 r と循環 c : 枝ごとに独立
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
		for (j = 0; j < ns; j++) {
			double *rj = &r[(size_t)j * nd];
			for (int m = 0; m <= gp_nimg(p); m++) {
				seg_t im;
				const seg_t *s = &p->seg[j];
				const double sg = (m > 0) ? gp_sign(p, m) : 1;
				double e[3];
				if (m > 0) {
					seg_image(p, s, m, &im);
					s = &im;
				}
				for (int k = 0; k < 3; k++) e[k] = sg * (s->x2[k] - s->x1[k]) / (s->len * 4 * PI);
				for (int k = p0; k < p0 + n; k++) {
					double a[4];
					panel_vecpot(&pan[k], s, rule, nr, a);
					for (int t = 0; t < pan[k].nt; t++) {
						for (int q = 0; q < pan[k].nv; q++) rj[pan[k].node[q]] += a[t] * dot(e, pan[k].curl[t][q]);
					}
				}
				if (h0[o + 1] == h0[o]) continue;
				if (p->mbody[o].kind == DBODY_PRISM) circ_prism(p, &p->mbody[o], &harm, &p->seg[j], m, ns, &c[((size_t)h0[o] * ns) + j]);
				else c[((size_t)h0[o] * ns) + j] += circulation(p, &p->mbody[o], &p->seg[j], m);
			}
		}

		const int err = body_solve(n, nd, &pan[p0], &v[((size_t)p0 * np) + p0], np, b, w, ns, r, nn, &g[p0], fld ? &ms->qs[o] : NULL);
		if (err == 1) goto nomem;
		if (err) goto singular;

		// M = V + N/χ のこの物体の行 (面積の平方根で割って正規化)
		const d_complex_t xi = d_inv(chi[o]);
		for (int k = p0; k < p0 + n; k++) {
			double *vk = &v[(size_t)k * np];
			for (int q = 0; q < np; q++) {
				// 鏡像は S (磁性体の中の作用素) を作った後の V だけに足す
				if (vg != NULL) vk[q] += vg[((size_t)k * np) + q];
				vk[q] /= sqrt(pan[k].area * pan[q].area);
			}
			for (int q = p0; q < p0 + n; q++) {
				const double x = 0.5 * (nn[((size_t)(k - p0) * n) + q - p0] + nn[((size_t)(q - p0) * n) + k - p0]);
				// 分散があるときは V と N を分けたまま持つ (v = V、vi = N)
				if (!disp) vk[q] += xi.r * x;
				if (lossy) vi[((size_t)k * np) + q] = disp ? x : (xi.i * x);
			}
		}
		if (fld) {
			ms->nv0[o + 1] = ms->nv0[o] + nd;
			ms->ls[o] = w;
			w = NULL;
		}
		prism_harm_free(&harm);
		free(b);
		free(w);
		free(r);
		free(u);
		free(nn);
		b = w = r = u = nn = NULL;
	}
	for (int k = 0; k < np; k++) {
		for (int q = 0; q < k; q++) v[((size_t)k * np) + q] = v[((size_t)q * np) + k] = 0.5 * (v[((size_t)k * np) + q] + v[((size_t)q * np) + k]);
	}

	// 磁荷の総和 = 0 : 一様な磁荷の向きを物体の最初の自由度に移して落とす
	for (int o = 0; o < nb; o++) {
		const int p0 = first[o], n = first[o + 1] - p0;
		double at = 0;
		for (int k = 0; k < n; k++) at += pan[p0 + k].area;
		for (int k = 0; k < n; k++) hh[k] = sqrt(pan[p0 + k].area / at);
		const double beta = 1 / (1 + hh[0]);
		hh[0] += 1;
		if (fld) {
			memcpy(&ms->hs[p0], hh, (size_t)n * sizeof(double));
			ms->beta[o] = beta;
		}
		reflect(np, v, p0, n, hh, beta, &hh[np]);
		if (lossy) reflect(np, vi, p0, n, hh, beta, &hh[np]);
		for (int k = 0; k < ns; k++) {
			double *gk = &g[((size_t)k * np) + p0];
			const double s = beta * ddotn(n, gk, hh);
			for (int q = 0; q < n; q++) gk[q] -= s * hh[q];
		}
	}
	int nu = 0;
	for (int k = 0, o = 0; k < np; k++) {
		if (k == first[o]) {
			o++;
			continue;
		}
		for (int q = 0, z = 0, t = 0; q < np; q++) {
			if (q == first[t]) {
				t++;
				continue;
			}
			v[((size_t)nu * (np - nb)) + z] = v[((size_t)k * np) + q];
			if (lossy) vi[((size_t)nu * (np - nb)) + z] = vi[((size_t)k * np) + q];
			z++;
		}
		nu++;
	}
	for (int k = 0; k < ns; k++) {
		double *gk = &g[(size_t)k * np];
		for (int q = 0, z = 0, t = 0; q < np; q++) {
			if (q == first[t]) t++;
			else gk[z++] = gk[q];
		}
	}

	if (disp) {
		if (p->ndc > 0) {
			ms->vol = (double *)calloc((size_t)nb, sizeof(double));
			if (ms->vol == NULL) goto nomem;
			for (int o = 0; o < nb; o++) {
				for (int k = first[o]; k < first[o + 1]; k++) {
					double y[3];
					for (int q = 0; q < 3; q++) y[q] = pan[k].x[0][q] - pan[first[o]].x[0][q];
					ms->vol[o] += dot(y, pan[k].n) * pan[k].area / 3;
				}
			}
		}
		if (fld) {
			ms->pan = pan;
			ms->nvt = ms->nv0[nb];
			pan = NULL;
		}
		const int err = disp_setup(p, ms, nu, np, first, v, vi, g, c, h0, qh);
		v = vi = g = c = qh = NULL;
		if (err == 1) goto nomem;
		if (err) goto singular;
		// μr が一定なら 1 回だけ (spice = 1 の出力は solve() の前なので、ここで足す)
		if (!msurf_disp(p) && msurf_freq(p, freq_at(p, 0))) goto done;
		goto report;
	}

	// (N/χ + V) τ = g。実の χ は L^-1 g の内積、複素の χ は LU
	if (!lossy) {
		if (dchol(nu, v)) goto singular;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
		for (j = 0; j < ns; j++) dfsub(nu, v, &g[(size_t)j * np]);
	}
	else {
		lu = (d_complex_t *)malloc((size_t)nu * nu * sizeof(d_complex_t));
		gam = (d_complex_t *)malloc((size_t)ns * nu * sizeof(d_complex_t));
		piv = (int *)malloc((size_t)nu * sizeof(int));
		if ((lu == NULL) || (gam == NULL) || (piv == NULL)) goto nomem;
		for (size_t k = 0; k < (size_t)nu * nu; k++) lu[k] = d_complex(v[k], vi[k]);
		if (lu_decomp(nu, lu, piv) >= 0) goto singular;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
		for (j = 0; j < ns; j++) {
			d_complex_t *x = &gam[(size_t)j * nu];
			for (int k = 0; k < nu; k++) x[k] = d_complex(g[((size_t)j * np) + k], 0);
			lu_solve(nu, lu, piv, x);
		}
	}

	// ΔLp = μ0 (g・τ + Σ χ Q c c)
	lp_add(p, p->lp, nu, np, g, gam, c, h0, qh, chi);
report:
	printf("magnetic surfaces = %d bodies, %d panels\n", nb, np);
	fprintf(fp_log, "magnetic surfaces = %d bodies, %d panels\n", nb, np);
	for (int o = 0; o < nb; o++) {
		const dbody_t *e = &p->mbody[o];
		if (e->nt <= 0) continue;
		fprintf(fp_log, "permeability table : body #%d, %d points, %g - %g Hz\n", o + 1, e->nt, e->tab[0], e->tab[3 * (e->nt - 1)]);
	}
	if (has_disp(p)) {
		fprintf(fp_log, "magnetic dispersion : %s\n", p->msf->one ? "one material, tridiagonal system per frequency" : "several materials, LU per frequency");
	}
	ret = 0;
	goto done;
singular:
	printf("%s\n", "*** mball / mrod / mprism : the surface matrix is not positive definite (the panels are too coarse for the shape; refine the divisions)");
	goto done;
nomem:
	printf("%s\n", "*** mball / mrod / mprism : malloc");
done:
	free(rule);
	free(v);
	free(vi);
	free(vg);
	free(w);
	free(b);
	free(r);
	free(u);
	free(nn);
	free(g);
	free(c);
	free(hh);
	free(qh);
	free(h0);
	prism_harm_free(&harm);
	free(pan);
	free(chi);
	free(lu);
	free(gam);
	free(piv);
	dsurf_free(m);
	return ret;
}

/*
磁性体のまわりの場 (平面波・遠方界・近傍界)

磁化 M = χ H は磁性体の中で発散も回転も無い (準静的) ので、外から見れば次のどちらでも書ける。
  磁荷   : 面密度 M・n = χσ = τ。  H = H_導体 (Biot-Savart) + H_入射 + ∫ τ (x - x')/4πR³ dS  (磁性体の中の H もこの式)
  表面電流 : K = M x n。  A = μ0 ∫ K/4πR dS で、E = -jωA、遠方界の放射ベクトル N += ∫ K exp(jk r^・x') dS
K は頂点の値 ψ = S^-1 P^T τ (= χΓ) と環状の芯の循環 χ c から K = Σ ψ_a curlφ_a + χ c h x n。

荷重は r_a = ∫ curlφ_a・A dS/μ0 (= -∫ φ_a n・H dS) と置いてあるので、解 t の符号は磁荷と逆 : τ = -t、K = +Σ ψ(t)_a curlφ_a。

平面波は A/μ0 = jE/(ωμ0) を同じ荷重に入れるだけで、枝の起電力は -jωμ0 [g_i・(N/χ + V)^-1 g_inc + χ c_i ∫ (A/μ0)・(h x n) dS]。
地板があるときは、荷重の側は反射波も含めた波の和、場の側は K と磁荷の鏡像の和になる。
放射ベクトルと同じ K と同じ求積 (三角形の重心) を使うので、送受の相反は離散化した後でも成り立つ。
閉じた面では ∫ curlφ dS = 0、∫ h x n dS = 0 なので、位相は物体の中心で割り出し、exp(jδ) - 1 だけを積分する (小さい物体で桁落ちしない)。
*/

// 環状の芯の界 h (軸のまわりに右回り、大きさ 1/ρ) と法線 n の h x n
static void ring_k(const dbody_t *b, const double *n, const double *x, double *k)
{
	double t[3], d[3], h[3], l = 0, z = 0, r2;
	for (int i = 0; i < 3; i++) {
		t[i] = b->c2[i] - b->c1[i];
		d[i] = x[i] - b->c1[i];
	}
	l = sqrt(dot(t, t));
	for (int i = 0; i < 3; i++) t[i] /= l;
	z = dot(d, t);
	for (int i = 0; i < 3; i++) d[i] -= z * t[i];
	r2 = dot(d, d);
	cross(t, d, h);
	for (int i = 0; i < 3; i++) h[i] /= r2;
	cross(h, n, k);
}

// 物体 o の穴 k のまわりの界 h の h x n。i = パネル、x = その上の点 (押し出しではパネルごとに一定)
static void hole_k(const struct msurf_t *m, const dbody_t *b, int o, int k, int i, const double *x, double *kh)
{
	if (m->hk[o] == NULL) ring_k(b, m->pan[i].n, x, kh);
	else memcpy(kh, &m->hk[o][3 * (((size_t)k * (m->first[o + 1] - m->first[o])) + (i - m->first[o]))], 3 * sizeof(double));
}

// exp(jk r^・x) を物体の中心 xc で割って 1 を引いた値
static d_complex_t phase1(double kw, const double *rh, const double *x, const double *xc)
{
	const double a = kw * ((rh[0] * (x[0] - xc[0])) + (rh[1] * (x[1] - xc[1])) + (rh[2] * (x[2] - xc[2]))), s = sin(0.5 * a);
	return d_complex(-2 * s * s, sin(a));
}

static void body_center(const dbody_t *b, double *xc)
{
	for (int i = 0; i < 3; i++) xc[i] = (b->kind == DBODY_BALL) ? b->c1[i] : (0.5 * (b->c1[i] + b->c2[i]));
}

/*
平面波の荷重 : y [nu] = g_inc (gam と同じ基底)、q [nh] = ∫ (A/μ0)・(h x n) dS (= Q c_inc)
wk [2 (np + nvt)] は作業域
*/
static void wave_load(const peec_t *p, const pw_wave_t *w, int nw, double kw, d_complex_t *y, d_complex_t *q, double *wk)
{
	const struct msurf_t *m = p->msf;
	const int np = m->np, nu = m->nu;
	const double ie = 1 / (kw * MU0 * C0);       // A/μ0 = jE/(ωμ0)、ωμ0 = k η0
	for (int c = 0, z = 0; c < 2; c++) {
		double *g = &wk[c * np], *r = &wk[2 * np];
		for (int o = 0; o < m->nb; o++) {
			const dbody_t *b = &p->mbody[o];
			const int p0 = m->first[o], n = m->first[o + 1] - p0, nd = m->nv0[o + 1] - m->nv0[o];
			double xc[3];
			const int h1 = m->h0[o], nh = m->h0[o + 1] - h1;
			for (int k = 0; (c == 0) && (k < nh); k++) q[h1 + k] = d_complex(0, 0);
			body_center(b, xc);
			for (int a = 0; a < nd; a++) r[a] = 0;
			for (int i = p0; i < p0 + n; i++) {
				const mpan_t *e = &m->pan[i];
				for (int t = 0; t < e->nt; t++) {
					for (int iw = 0; iw < nw; iw++) {
						const double ph = kw * dot(w[iw].rh, xc);
						const d_complex_t f = d_mul(d_mul(w[iw].e0, d_complex(cos(ph), sin(ph))), phase1(kw, w[iw].rh, e->cen[t], xc));
						const d_complex_t v = d_rmul(ie * e->at[t], d_complex(-f.i, f.r));
						for (int a = 0; a < e->nv; a++) r[e->node[a]] += ((c == 0) ? v.r : v.i) * dot(w[iw].ev, e->curl[t][a]);
						for (int k = 0; (c == 0) && (k < nh); k++) {
							double kh[3];
							hole_k(m, b, o, k, i, e->cen[t], kh);
							q[h1 + k] = d_add(q[h1 + k], d_rmul(dot(w[iw].ev, kh), v));
						}
					}
				}
			}
			dfsub(nd, m->ls[o], r);
			for (int i = 0; i < n; i++) g[p0 + i] = ddotn(nd, &m->qs[o][(size_t)i * nd], r) / sqrt(m->pan[p0 + i].area);
			const double x = m->beta[o] * ddotn(n, &g[p0], &m->hs[p0]);
			for (int i = 0; i < n; i++) g[p0 + i] -= x * m->hs[p0 + i];
		}
		z = 0;
		for (int i = 0, o = 0; i < np; i++) {
			if (i == m->first[o]) o++;
			else g[z++] = g[i];
		}
		if (m->one) {
			// y = Q^T L^-1 g
			dfsub(nu, m->v, g);
			for (int k = 0; k < nu - 1; k++) {
				double e, *u = &wk[2 * np];
				const double be = house(nu, m->n, k, u, &e);
				const double x = be * ddotn(nu - k - 1, &g[k + 1], u);
				for (int i = 0; (be != 0) && (i < nu - k - 1); i++) g[k + 1 + i] -= x * u[i];
			}
		}
	}
	for (int k = 0; k < nu; k++) y[k] = d_complex(wk[k], wk[np + k]);
}

static double *wave_work(const struct msurf_t *m)
{
	return (double *)malloc((size_t)2 * (m->np + (size_t)((m->nvt > m->np) ? m->nvt : m->np)) * sizeof(double));
}

// 平面波が磁性体を磁化して枝に作る起電力の分を、右辺 b [nseg] に足す (msurf_freq() の後で呼ぶ)
int msurf_rhs(const peec_t *p, double f, const pw_wave_t *w, int nw, double kw, d_complex_t *b)
{
	const struct msurf_t *m = p->msf;
	if (p->vsf != NULL) return satv_rhs(p, f, w, nw, kw, b);
	const int nu = m->nu, ns = p->nseg;
	d_complex_t *y = (d_complex_t *)malloc((size_t)(nu + m->h0[m->nb]) * sizeof(d_complex_t));
	double *wk = wave_work(m);
	const int bad = (y == NULL) || (wk == NULL);
	if (!bad) {
		wave_load(p, w, nw, kw, y, &y[nu], wk);
		for (int j = 0; j < ns; j++) {
			d_complex_t s = d_complex(0, 0);
			for (int k = 0; k < nu; k++) s = d_add(s, d_mul(m->gam[((size_t)j * nu) + k], y[k]));
			for (int o = 0; o < m->nb; o++) {
				for (int k = m->h0[o]; k < m->h0[o + 1]; k++) s = d_add(s, d_rmul(m->c[((size_t)k * ns) + j], d_mul(m->chi[o], y[nu + k])));
			}
			b[j] = d_add(b[j], d_mul(d_complex(0, 2 * PI * f * MU0), s));
		}
	}
	free(y);
	free(wk);
	return bad;
}

// 磁化の状態の長さ : パネルの t [np]、頂点の ψ [nvt]、穴の χ c [nh]
int msurf_nstate(const peec_t *p)
{
	const struct msurf_t *m = p->msf;
	if (p->vsf != NULL) return SATV_NST * satv_ncell(p);
	return m->np + m->nvt + m->h0[m->nb];
}

// 枝の電流 cur (と、nw > 0 なら平面波) による磁化の状態 x を求める (msurf_freq() の後で呼ぶ)
int msurf_state(const peec_t *p, const d_complex_t *cur, const pw_wave_t *w, int nw, double kw, d_complex_t *x)
{
	const struct msurf_t *m = p->msf;
	if (p->vsf != NULL) return satv_state(p, cur, w, nw, kw, x);
	const int nu = m->nu, ns = p->nseg, np = m->np, nb = m->nb, nh = m->h0[nb];
	d_complex_t *t = (d_complex_t *)calloc((size_t)(3 * nu) + (2 * (size_t)nh) + 1, sizeof(d_complex_t)), *z = (t != NULL) ? &t[3 * nu] : NULL;
	double *wk = wave_work(m);
	int bad = (t == NULL) || (wk == NULL);
	if (bad) goto done;
	if (nw > 0) {
		wave_load(p, w, nw, kw, t, z, wk);
		// c = Q^-1 ∫ (A/μ0)・(h x n) dS
		for (int k = 0; k < nh; k++) z[nh + k] = z[k];
		for (int k = 0; k < nh; k++) {
			z[k] = d_complex(0, 0);
			for (int l = 0; l < nh; l++) z[k] = d_add(z[k], d_rmul(m->qi[((size_t)k * nh) + l], z[nh + l]));
		}
		if (m->one) {
			// 実部と虚部を別の右辺として解く
			double *y = (double *)malloc((size_t)2 * nu * sizeof(double));
			d_complex_t *f = (d_complex_t *)malloc((size_t)4 * nu * sizeof(d_complex_t));
			int *sw = (int *)malloc((size_t)nu * sizeof(int));
			bad = (y == NULL) || (f == NULL) || (sw == NULL);
			for (int k = 0; !bad && (k < nu); k++) {
				y[k] = t[k].r;
				y[nu + k] = t[k].i;
			}
			bad = bad || tri_solve(nu, m->td, m->te, m->chi[0], 2, y, &t[nu], f, sw);
			for (int k = 0; !bad && (k < nu); k++) t[k] = d_mul(m->chi[0], d_add(t[nu + k], d_complex(-t[(2 * nu) + k].i, t[(2 * nu) + k].r)));
			free(y);
			free(f);
			free(sw);
			if (bad) goto done;
		}
		else lu_solve(nu, m->lu, m->piv, t);
	}
	for (int j = 0; j < ns; j++) {
		for (int k = 0; k < nu; k++) t[k] = d_add(t[k], d_mul(cur[j], m->gam[((size_t)j * nu) + k]));
		for (int k = 0; k < nh; k++) z[k] = d_add(z[k], d_rmul(m->c[((size_t)k * ns) + j], cur[j]));
	}
	if (m->one) {
		// t <- L^-T Q t
		for (int k = nu - 2; k >= 0; k--) {
			double e;
			const double be = house(nu, m->n, k, wk, &e);
			d_complex_t s = d_complex(0, 0);
			if (be == 0) continue;
			for (int i = 0; i < nu - k - 1; i++) s = d_add(s, d_rmul(be * wk[i], t[k + 1 + i]));
			for (int i = 0; i < nu - k - 1; i++) t[k + 1 + i] = d_sub(t[k + 1 + i], d_rmul(wk[i], s));
		}
		for (int k = nu - 1; k >= 0; k--) {
			const double *l = &m->v[(size_t)k * nu];
			t[k] = d_rmul(1 / l[k], t[k]);
			for (int i = 0; i < k; i++) t[i] = d_sub(t[i], d_rmul(l[i], t[k]));
		}
	}
	for (int o = 0, u = 0; o < nb; o++) {
		const int p0 = m->first[o], n = m->first[o + 1] - p0, nd = m->nv0[o + 1] - m->nv0[o];
		d_complex_t s = d_complex(0, 0), *ps = &x[np + m->nv0[o]];
		x[p0] = d_complex(0, 0);
		for (int i = 1; i < n; i++) x[p0 + i] = t[u++];
		for (int i = 0; i < n; i++) s = d_add(s, d_rmul(m->beta[o] * m->hs[p0 + i], x[p0 + i]));
		for (int i = 0; i < n; i++) x[p0 + i] = d_rmul(1 / sqrt(m->pan[p0 + i].area), d_sub(x[p0 + i], d_rmul(m->hs[p0 + i], s)));
		// ψ = Ls^-T (Ls^-1 P^T) t
		for (int a = 0; a < nd; a++) ps[a] = d_complex(0, 0);
		for (int i = 0; i < n; i++) {
			const double *q = &m->qs[o][(size_t)i * nd];
			for (int a = 0; a < nd; a++) ps[a] = d_add(ps[a], d_rmul(q[a], x[p0 + i]));
		}
		for (int a = nd - 1; a >= 0; a--) {
			const double *l = &m->ls[o][(size_t)a * nd];
			ps[a] = d_rmul(1 / l[a], ps[a]);
			for (int i = 0; i < a; i++) ps[i] = d_sub(ps[i], d_rmul(l[i], ps[a]));
		}
		for (int k = m->h0[o]; k < m->h0[o + 1]; k++) x[np + m->nvt + k] = d_mul(m->chi[o], z[k]);
	}
done:
	free(t);
	free(wk);
	return bad;
}

// 三角形 t の表面電流のうち頂点の値で決まる分 (一定)
static void tri_current(const mpan_t *e, int t, const d_complex_t *ps, d_complex_t *k)
{
	for (int i = 0; i < 3; i++) {
		k[i] = d_complex(0, 0);
		for (int a = 0; a < e->nv; a++) k[i] = d_add(k[i], d_rmul(e->curl[t][a][i], ps[e->node[a]]));
	}
}

// 遠方界の放射ベクトル nv に磁化の分を足す (x = NULL なら何もしない)
void msurf_ff_add(const peec_t *p, const d_complex_t *x, double kw, const double rh[3], d_complex_t nv[3])
{
	const struct msurf_t *m = p->msf;
	if (x == NULL) return;
	if (p->vsf != NULL) {
		satv_ff_add(p, x, kw, rh, nv);
		return;
	}
	for (int o = 0; o < m->nb; o++) {
		const dbody_t *b = &p->mbody[o];
		const d_complex_t *ps = &x[m->np + m->nv0[o]], *cr = &x[m->np + m->nvt + m->h0[o]];
		const int nh = m->h0[o + 1] - m->h0[o];
		for (int im = 0; im <= gp_nimg(p); im++) {
			const double sg = (im > 0) ? gp_sign(p, im) : 1;
			d_complex_t s[3] = {{0, 0}, {0, 0}, {0, 0}};
			double xc[3];
			body_center(b, xc);
			if (im > 0) gp_pt(p, im, xc);
			for (int i = m->first[o]; i < m->first[o + 1]; i++) {
				const mpan_t *e = &m->pan[i];
				for (int t = 0; t < e->nt; t++) {
					d_complex_t k[3];
					double kr[3], ki[3], y[3] = {e->cen[t][0], e->cen[t][1], e->cen[t][2]};
					tri_current(e, t, ps, k);
					for (int c = 0; c < 3; c++) {
						kr[c] = k[c].r;
						ki[c] = k[c].i;
					}
					for (int l = 0; l < nh; l++) {
						double kh[3];
						hole_k(m, b, o, l, i, y, kh);
						for (int c = 0; c < 3; c++) {
							kr[c] += kh[c] * cr[l].r;
							ki[c] += kh[c] * cr[l].i;
						}
					}
					if (im > 0) {
						gp_pt(p, im, y);
						gp_vec(p, im, kr);
						gp_vec(p, im, ki);
					}
					const d_complex_t v = d_rmul(sg * e->at[t], phase1(kw, rh, y, xc));
					for (int c = 0; c < 3; c++) s[c] = d_add(s[c], d_mul(v, d_complex(kr[c], ki[c])));
				}
			}
			const double ph = kw * dot(rh, xc);
			for (int c = 0; c < 3; c++) nv[c] = d_add(nv[c], d_mul(d_complex(cos(ph), sin(ph)), s[c]));
		}
	}
}

// 点 pt の近傍界 (準静的) に磁化の分を足す。面の積分は閉形式 (h x n の変化の分だけ 7 点の求積)
void msurf_nf_add(const peec_t *p, const d_complex_t *x, double omega, const double *pt, d_complex_t *ev, d_complex_t *hv)
{
	const struct msurf_t *m = p->msf;
	if (p->vsf != NULL) {
		satv_nf_add(p, x, omega, pt, ev, hv);
		return;
	}
	double rule[MS_NQ][4];
	const int nq = tri_quad(2, rule);
	d_complex_t a[3] = {{0, 0}, {0, 0}, {0, 0}};
	for (int o = 0; o < m->nb; o++) {
		const dbody_t *b = &p->mbody[o];
		const d_complex_t *ps = &x[m->np + m->nv0[o]], *cr = &x[m->np + m->nvt + m->h0[o]];
		const int nh = m->h0[o + 1] - m->h0[o];
		for (int i = m->first[o]; i < m->first[o + 1]; i++) {
			const mpan_t *e0 = &m->pan[i];
			for (int im = 0; im <= gp_nimg(p); im++) {
				mpan_t e;
				double v[4], h[3] = {0, 0, 0};
				const double sg = (im > 0) ? gp_sign(p, im) : 1, w = image_panel(p, e0, im, &e);
				panel_pot(&e, pt, 0, v, NULL, h);
				for (int c = 0; c < 3; c++) hv[c] = d_sub(hv[c], d_rmul(w * h[c] / (4 * PI), x[i]));
				for (int t = 0; t < e.nt; t++) {
					d_complex_t k[3];
					tri_current(&e, t, ps, k);
					for (int c = 0; c < 3; c++) a[c] = d_add(a[c], d_rmul(w * v[t], k[c]));
					for (int l = 0; l < nh; l++) {
						double k0[3], s[3];
						hole_k(m, b, o, l, i, e0->cen[t], k0);
						if (im > 0) gp_vec(p, im, k0);
						for (int c = 0; c < 3; c++) s[c] = v[t] * k0[c];
						for (int q = 0; (m->hk[o] == NULL) && (q < nq); q++) {
							double y[3], kq[3], d[3];
							tri_point(e0, t, rule[q], y);
							hole_k(m, b, o, l, i, y, kq);
							if (im > 0) {
								gp_pt(p, im, y);
								gp_vec(p, im, kq);
							}
							for (int c = 0; c < 3; c++) d[c] = pt[c] - y[c];
							const double r = sqrt(dot(d, d));
							for (int c = 0; (r > 0) && (c < 3); c++) s[c] += e.at[t] * rule[q][3] * (kq[c] - k0[c]) / r;
						}
						for (int c = 0; c < 3; c++) a[c] = d_add(a[c], d_rmul(sg * s[c], cr[l]));
					}
				}
			}
		}
	}
	for (int c = 0; c < 3; c++) ev[c] = d_add(ev[c], d_mul(d_complex(0, -omega * MU0 / (4 * PI)), a[c]));
}

// 一様な面密度 1 の三角形の界 ∫(x - y)/R³ dS (閉形式) を h に w 倍で足す。戻り値は w ∫dS/R
double tri_field(const double *y0, const double *y1, const double *y2, const double *x, double w, double *h)
{
	mpan_t s;
	double e1[3], e2[3], v[4], u[3] = {0, 0, 0};
	memset(&s, 0, sizeof(s));
	s.nv = 3;
	s.nt = 1;
	for (int c = 0; c < 3; c++) {
		s.x[0][c] = y0[c];
		s.x[1][c] = y1[c];
		s.x[2][c] = y2[c];
		s.x[3][c] = y0[c];
		e1[c] = y1[c] - y0[c];
		e2[c] = y2[c] - y0[c];
	}
	cross(e1, e2, s.n);
	const double a = sqrt(dot(s.n, s.n));
	if (!(a > 0)) return 0;
	for (int c = 0; c < 3; c++) s.n[c] /= a;
	panel_pot(&s, x, 0, v, NULL, u);
	for (int c = 0; c < 3; c++) h[c] += w * u[c];
	return w * v[0];
}

/*
面のセル s (リボン・多角形・体積セル、wid > 0) の、幅で割った界 h = ∫(x - y)/R³ dS / wid (閉形式) と、戻り値 ∫dS/R / wid。
im は鏡像 (幾何だけ)。体積セルは厚み方向の Gauss の 2 点 (panel_vecpot() と同じ)
*/
double cell_field(const seg_t *s, const peec_t *p, int im, const double *x, double *h)
{
	double w[3] = {0, 0, 0}, v[POLY_MAX][3], sum = 0;
	const int nv = (s->npv > 0) ? s->npv : 4, nl = s->vol ? 2 : 1;
	for (int c = 0; c < 3; c++) h[c] = 0;
	if (nl == 2) {
		const double d[3] = {s->x2[0] - s->x1[0], s->x2[1] - s->x1[1], s->x2[2] - s->x1[2]};
		cross(d, s->wv, w);
		const double l = s->thick / (2 * sqrt(3) * sqrt(dot(w, w)));
		for (int c = 0; c < 3; c++) w[c] *= l;
	}
	for (int k = 0; k < nl; k++) {
		double a[3];
		for (int c = 0; c < 3; c++) {
			// 多角形は扇の基点 papex から分ける (凸とは限らない)
			a[c] = ((s->npv > 0) ? s->papex[c] : (0.5 * (s->x1[c] + s->x2[c]))) + ((k ? -1 : 1) * w[c]);
			for (int i = 0; i < nv; i++) {
				v[i][c] = (s->npv > 0) ? s->pv[(3 * i) + c]
					: ((((i == 0) || (i == 3)) ? s->x1[c] : s->x2[c]) + (((i < 2) ? -0.5 : 0.5) * s->wid * s->wv[c]));
				v[i][c] += (k ? -1 : 1) * w[c];
			}
		}
		if (im > 0) {
			gp_pt(p, im, a);
			for (int i = 0; i < nv; i++) gp_pt(p, im, v[i]);
		}
		for (int i = 0; i < nv; i++) sum += tri_field(a, v[i], v[(i + 1) % nv], x, 1 / (nl * s->wid), h);
	}
	return sum;
}

/*
枝 s (1 A) の点 x での 4π H = t × ∫(x - y)/R³ (鏡像 im は幾何だけ。電流の符号は呼び出し側)。線分も面のセルも閉形式
*/
void branch_field(const seg_t *s, const peec_t *p, int im, const double *x, double *o)
{
	double x1[3], x2[3], t[3], h[3] = {0, 0, 0};
	for (int c = 0; c < 3; c++) {
		x1[c] = s->x1[c];
		x2[c] = s->x2[c];
	}
	if (im > 0) {
		gp_pt(p, im, x1);
		gp_pt(p, im, x2);
	}
	for (int c = 0; c < 3; c++) t[c] = (x2[c] - x1[c]) / s->len;
	if ((s->npv <= 0) && (s->wid <= 0)) {
		double a[3], b[3], d[3];
		for (int c = 0; c < 3; c++) {
			a[c] = x[c] - x1[c];
			b[c] = x[c] - x2[c];
		}
		const double u1 = dot(a, t), u2 = dot(b, t);
		for (int c = 0; c < 3; c++) d[c] = a[c] - (u1 * t[c]);
		const double r2 = dot(d, d);
		if (r2 > 0) {
			for (int c = 0; c < 3; c++) h[c] = d[c] * ((u1 / sqrt(dot(a, a))) - (u2 / sqrt(dot(b, b)))) / r2;
		}
	}
	else cell_field(s, p, im, x, h);
	cross(t, h, o);
}

/*
点 pt の B/μ0 (準静的) : 枝の電流 cur の界と、磁化の状態 x の等価な表面電流 K = M x n の界。

芯の中の H は、線の界と磁荷の界という大きな値の差 (およそ 1/μr) なので、B = μ0 μr H とすると離散化の誤差が μr 倍になる。
表面電流から求めた B には、この桁落ちが無い
*/
void msurf_b(const peec_t *p, const d_complex_t *cur, const d_complex_t *x, const double *pt, d_complex_t *bv)
{
	const struct msurf_t *m = p->msf;
	double rule[MS_NQ][4];
	const int nq = tri_quad(2, rule);
	d_complex_t a[3] = {{0, 0}, {0, 0}, {0, 0}};
	for (int j = 0; j < p->nseg; j++) {
		for (int im = 0; im <= gp_nimg(p); im++) {
			double h[3];
			branch_field(&p->seg[j], p, im, pt, h);
			for (int c = 0; c < 3; c++) a[c] = d_add(a[c], d_rmul(((im > 0) ? gp_sign(p, im) : 1) * h[c], cur[j]));
		}
	}
	for (int o = 0; o < m->nb; o++) {
		const dbody_t *b = &p->mbody[o];
		const d_complex_t *ps = &x[m->np + m->nv0[o]], *cr = &x[m->np + m->nvt + m->h0[o]];
		const int nh = m->h0[o + 1] - m->h0[o];
		for (int i = m->first[o]; i < m->first[o + 1]; i++) {
			const mpan_t *e0 = &m->pan[i];
			for (int im = 0; im <= gp_nimg(p); im++) {
				mpan_t e;
				const double sg = (im > 0) ? gp_sign(p, im) : 1, w = image_panel(p, e0, im, &e);
				for (int t = 0; t < e.nt; t++) {
					// 三角形 1 枚の ∫(x - y)/R³ dS
					const double *y0 = (e.nt == 1) ? e.x[0] : e.x[e.nv], *y1 = (e.nt == 1) ? e.x[1] : e.x[t], *y2 = (e.nt == 1) ? e.x[2] : e.x[(t + 1) % e.nv];
					double h[3] = {0, 0, 0};
					d_complex_t k[3];
					tri_field(y0, y1, y2, pt, 1, h);
					tri_current(&e, t, ps, k);
					for (int c = 0; c < 3; c++) {
						const int c1 = (c + 1) % 3, c2 = (c + 2) % 3;
						a[c] = d_add(a[c], d_rmul(w, d_sub(d_rmul(h[c2], k[c1]), d_rmul(h[c1], k[c2]))));
					}
					for (int l = 0; l < nh; l++) {
						double k0[3], u[3];
						hole_k(m, b, o, l, i, e0->cen[t], k0);
						if (im > 0) gp_vec(p, im, k0);
						cross(k0, h, u);
						for (int q = 0; (m->hk[o] == NULL) && (q < nq); q++) {
							double y[3], kq[3], d[3], g[3];
							tri_point(e0, t, rule[q], y);
							hole_k(m, b, o, l, i, y, kq);
							if (im > 0) {
								gp_pt(p, im, y);
								gp_vec(p, im, kq);
							}
							for (int c = 0; c < 3; c++) {
								d[c] = pt[c] - y[c];
								kq[c] -= k0[c];
							}
							const double r = sqrt(dot(d, d));
							cross(kq, d, g);
							for (int c = 0; (r > 0) && (c < 3); c++) u[c] += e.at[t] * rule[q][3] * g[c] / (r * r * r);
						}
						for (int c = 0; c < 3; c++) a[c] = d_add(a[c], d_rmul(sg * u[c], cr[l]));
					}
				}
			}
		}
	}
	for (int c = 0; c < 3; c++) bv[c] = d_rmul(1 / (4 * PI), a[c]);
}
