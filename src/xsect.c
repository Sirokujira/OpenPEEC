/*
xsect.c

多導体の伝送線路 (mtl) の L / C / R / Rs を断面の寸法 (mtl_wire / mtl_ref) から求める

断面は円だけ : 信号導体 = 丸線 n 本、基準導体 = 地板 (y = 0) / 丸線 / 円筒シールド (中心は原点)。
媒質は均質 (εr = mtl_er)、磁界は導体に入らない (高周波の外部インダクタンス) とする。

円ごとに電荷を多重極で展開した 2 次元の静電界を解く (φ = p / (2π ε))

  p(z) = Σ_c { -λ_c ln|z - z_c| + Re Σ_m A_cm (r_c / (z - z_c))^m }
         + (地板) 鏡像 : 中心 conj(z_c)、-λ_c、-conj(A_cm)
         + (シールド) Re Σ_K B_K (z / R)^K + Λ ln R    (Λ = Σ λ_c、シールドの電位 = 0)

境界条件は、どの円の上でも p が定数。他の円の展開を自分の中心へ移す公式は厳密 (二項係数) なので、
高調波 k ごとに A_ck + conj(L_ck) = 0 (L = 他から来た局所展開の係数) の連立一次方程式になる。
打ち切り次数 M だけが近似で、誤差は等比的に減る。M は結果が変わらなくなるまで倍にする。

  P  : p = P λ (基準導体に対する電位、線の基準では戻りの電荷 -Σλ を基準に置く)
  L  = μ0/(2π) P,   C = 2π ε P^-1        (L C = μ0 ε の単位行列)
  Rs = Σ_導体 sqrt(π μ0/σ) ∮ js_i js_j dl  (js = 1 A あたりの表面電流密度。TEM では表面電荷と同じ分布)
  R  = 直流抵抗 1/(σ π r^2) (基準の丸線は全要素に入る。地板とシールドは 0)

絶縁被覆 (mtl_coat、外半径 b、比誘電率 εc) : 多重極の半径を b に取ると、被覆の中の解
(ρ/a)^k - (a/ρ)^k との接続 (b で電位と電束が連続) は高調波ごとの反射係数になる

  A_ck + Γ_k conj(L_ck) = 0,  Γ_k = (εc g - ε)/(εc g + ε),  g = (1 + s)/(1 - s),  s = (a/b)^2k

導体の電位には λ (ε/εc) ln(b/a) を足す。裸の線は Γ = 1。磁界には効かないので L と Rs は裸の断面で
解き、C だけを被覆込みで解く (L C はもう単位行列の定数倍ではない)。
誘電損は C の斉次性 Σ_i ε_i ∂C/∂ε_i = C を使い、材料ごとの tanδ の重み付きの和
  Cd = tanδ (C - D) + tanδ被覆 D,   D = Σ_被覆 εc ∂C/∂εc        (G = ω Cd)

周波数依存の厳密な Zs (mtl_skin = 1) : L + R + Rs sqrt(f) に分けず、円柱導体の中の渦電流も解く。
横磁界の高調波 k に対する反射係数を 1 から Γ_k(f) = I_{k+1}(κa)/I_{k-1}(κa) (skin.c) に替えると

  Zs_ij = jω μ0/(2π) P_ij(f) + Σ_導体 q_i q_j Zint(f)      (Zint = 孤立した円柱の内部インピーダンス)

P(f) は複素数になり、近接効果の損失は虚部に入る。連立方程式の実の係数は周波数に依らないので 1 回だけ
作り、行に Γ_k(f) を掛けて周波数ごとに解く。地板だけは表皮抵抗の近似 (Rs sqrt(f) (1 + j)) のまま。
*/

#include "peec.h"

#define XS_MAXM 128             // 多重極の次数の上限

typedef struct {
	int    nc;                    // 円 (信号導体 + 基準の丸線) の数
	int    plane, shield;         // 基準導体の種類
	double rs;                    // シールドの内半径
	double x[MTL_MAXN + 1], y[MTL_MAXN + 1];
	double r[MTL_MAXN + 1];       // 多重極の半径 (裸の線は導体、被覆があれば被覆の外半径)
	double a[MTL_MAXN + 1];       // 導体の半径
	double ec[MTL_MAXN + 1];      // 被覆の比誘電率 / 周りの比誘電率
} xs_t;

// mtl_skin = 1 で周波数ごとに使うもの
struct xskin_t {
	int    n, nc, nb, mm, nu;     // 信号導体、円、円 + シールド、次数、実の未知数 2 mm nb
	double a[MTL_MAXN + 2];       // 半径 (シールドは内半径)
	double sg[MTL_MAXN + 2];      // 導電率
	double ro;                    // シールドの外半径
	double *q, *pot, *co, *mat, *cst, *w;  // w = 地板の ∫ js_i js_j dx sqrt(π μ0/σ) (無ければ 0)
};

// 実の連立一次方程式 a x = b (部分ピボット、b は nrhs 列の行優先、解で上書き)
static int rsolve(int n, double *a, int nrhs, double *b)
{
	for (int k = 0; k < n; k++) {
		int m = k;
		for (int i = k + 1; i < n; i++) {
			if (fabs(a[((size_t)i * n) + k]) > fabs(a[((size_t)m * n) + k])) m = i;
		}
		double *ak = &a[(size_t)k * n], *bk = &b[(size_t)k * nrhs];
		if (m != k) {
			double *am = &a[(size_t)m * n], *bm = &b[(size_t)m * nrhs];
			for (int j = k; j < n; j++) {
				const double t = ak[j];
				ak[j] = am[j];
				am[j] = t;
			}
			for (int j = 0; j < nrhs; j++) {
				const double t = bk[j];
				bk[j] = bm[j];
				bm[j] = t;
			}
		}
		if (ak[k] == 0) return 1;
		for (int i = k + 1; i < n; i++) {
			double *ai = &a[(size_t)i * n], *bi = &b[(size_t)i * nrhs];
			const double f = ai[k] / ak[k];
			if (f == 0) continue;
			for (int j = k + 1; j < n; j++) ai[j] -= f * ak[j];
			for (int j = 0; j < nrhs; j++) bi[j] -= f * bk[j];
		}
	}
	for (int k = n - 1; k >= 0; k--) {
		const double *ak = &a[(size_t)k * n];
		double *bk = &b[(size_t)k * nrhs];
		for (int j = 0; j < nrhs; j++) {
			double t = bk[j];
			for (int i = k + 1; i < n; i++) t -= ak[i] * b[((size_t)i * nrhs) + j];
			bk[j] = t / ak[k];
		}
	}
	return 0;
}

// 方程式 A_row + conj(Σ T A_col) = 0 に T を 1 個足す。cj = 1 なら T conj(A_col)
static void addt(double *a, int nu, int row, int col, d_complex_t t, int cj)
{
	double *re = &a[((size_t)2 * row * nu) + (2 * col)];
	double *im = &a[(((size_t)(2 * row) + 1) * nu) + (2 * col)];
	const double s = cj ? -1 : 1;
	re[0] += t.r;
	re[1] -= s * t.i;
	im[0] -= t.i;
	im[1] -= s * t.r;
}

// 次数 mm の連立方程式の係数を作る (反射係数を掛ける前、対角の 1 も足さない)。q[(励振 e) * nc + c] = 電荷 λ。
// pot[e * nc + c] = 円 c の電位 p、co = 係数 (行 = 2 * (ブロック * mm + m - 1) + {実, 虚}、列 = e)
// a = 係数行列 [nu x nu]、cst = 円の電位への係数の寄与 [nc x nu] (どちらも 0 で渡す)
static void xs_build(const xs_t *g, int mm, int ne, const double *q, double *pot, double *co, double *a, double *cst)
{
	const int nc = g->nc, nu = 2 * mm * (nc + g->shield);
	memset(co, 0, (size_t)nu * ne * sizeof(double));
	memset(pot, 0, (size_t)ne * nc * sizeof(double));
	for (int c = 0; c < nc; c++) {
		for (int d = 0; d < nc; d++) {
			for (int img = 0; img <= g->plane; img++) {
				const double sg = img ? -1 : 1;
				if ((c == d) && !img) {
					for (int e = 0; e < ne; e++) {
						pot[(e * nc) + c] -= q[(e * nc) + c] * (log(g->r[c]) - (log(g->r[c] / g->a[c]) / g->ec[c]));
					}
					continue;
				}
				const d_complex_t dd = d_complex(g->x[c] - g->x[d], g->y[c] - (sg * g->y[d]));
				const d_complex_t di = d_inv(dd);
				const d_complex_t w = d_rmul(g->r[d], di), v = d_rmul(-g->r[c], di);
				// 線電荷 : -λ ln|D| と λ v^k / k
				for (int e = 0; e < ne; e++) pot[(e * nc) + c] -= sg * q[(e * nc) + d] * log(d_abs(dd));
				d_complex_t vk = d_complex(1, 0);
				for (int k = 1; k <= mm; k++) {
					vk = d_mul(vk, v);
					const int row = 2 * ((c * mm) + k - 1);
					for (int e = 0; e < ne; e++) {
						const double lk = sg * q[(e * nc) + d] / k;
						co[((size_t)row * ne) + e] -= lk * vk.r;
						co[((size_t)(row + 1) * ne) + e] += lk * vk.i;
					}
				}
				// 多重極 : A_m w^m Σ_k C(m+k-1, k) v^k
				d_complex_t wm = d_complex(sg, 0);
				for (int m = 1; m <= mm; m++) {
					wm = d_mul(wm, w);
					const int col = (d * mm) + m - 1;
					cst[((size_t)c * nu) + (2 * col)] += wm.r;
					cst[((size_t)c * nu) + (2 * col) + 1] -= sg * wm.i;     // Re(T conj(A)) の符号は sg に含む
					d_complex_t t = wm;
					for (int k = 1; k <= mm; k++) {
						t = d_rmul((double)(m + k - 1) / k, d_mul(t, v));
						addt(a, nu, (c * mm) + k - 1, col, t, img);
					}
				}
			}
		}
		if (g->shield) {
			const d_complex_t zc = d_rmul(1 / g->rs, d_complex(g->x[c], g->y[c]));
			const double rc = g->r[c] / g->rs;
			for (int e = 0; e < ne; e++) {
				for (int d = 0; d < nc; d++) pot[(e * nc) + c] += q[(e * nc) + d] * log(g->rs);
			}
			// 円 c から見た B_K (z/R)^K の局所展開 : C(K, k) zc^(K-k) rc^k
			double rk = 1;
			for (int k = 0; k <= mm; k++) {
				d_complex_t t = d_complex(rk, 0);
				for (int kk = k; kk <= mm; kk++) {
					if (kk >= 1) {
						const int col = (nc * mm) + kk - 1;
						if (k == 0) {
							cst[((size_t)c * nu) + (2 * col)] += t.r;
							cst[((size_t)c * nu) + (2 * col) + 1] -= t.i;
						}
						else addt(a, nu, (c * mm) + k - 1, col, t, 0);
					}
					t = d_rmul((double)(kk + 1) / (kk + 1 - k), d_mul(t, zc));
				}
				rk *= rc;
			}
			// シールドの上の (R/z)^K の係数 : λ zc^K / K と A_m rc^m C(K-1, K-m) zc^(K-m)
			d_complex_t zk = d_complex(1, 0);
			for (int kk = 1; kk <= mm; kk++) {
				zk = d_mul(zk, zc);
				const int row = 2 * ((nc * mm) + kk - 1);
				for (int e = 0; e < ne; e++) {
					co[((size_t)row * ne) + e] -= q[(e * nc) + c] * zk.r / kk;
					co[((size_t)(row + 1) * ne) + e] += q[(e * nc) + c] * zk.i / kk;
				}
			}
			double rm = 1;
			for (int m = 1; m <= mm; m++) {
				rm *= rc;
				d_complex_t t = d_complex(rm, 0);
				for (int kk = m; kk <= mm; kk++) {
					addt(a, nu, (nc * mm) + kk - 1, (c * mm) + m - 1, t, 0);
					t = d_rmul((double)kk / (kk + 1 - m), d_mul(t, zc));
				}
			}
		}
	}

}

// 次数 mm で解く (導体の反射は 1、被覆があればその反射係数)
static int xs_solve(const xs_t *g, int mm, int ne, const double *q, double *pot, double *co)
{
	const int nc = g->nc, nu = 2 * mm * (nc + g->shield);
	double *a = (double *)calloc((size_t)nu * nu, sizeof(double));
	double *cst = (double *)calloc((size_t)nc * nu, sizeof(double));
	xs_build(g, mm, ne, q, pot, co, a, cst);

	// 被覆の反射係数を行に掛けてから、対角の 1 を足す
	for (int c = 0; c < nc; c++) {
		if (g->r[c] == g->a[c]) continue;
		for (int k = 1; k <= mm; k++) {
			const double s = pow(g->a[c] / g->r[c], 2 * k), eg = g->ec[c] * (1 + s) / (1 - s);
			const double gam = (eg - 1) / (eg + 1);
			for (int row = 2 * ((c * mm) + k - 1), t = 0; t < 2; t++, row++) {
				for (int j = 0; j < nu; j++) a[((size_t)row * nu) + j] *= gam;
				for (int e = 0; e < ne; e++) co[((size_t)row * ne) + e] *= gam;
			}
		}
	}
	for (int i = 0; i < nu; i++) a[((size_t)i * nu) + i] += 1;

	const int ierr = rsolve(nu, a, ne, co);
	for (int e = 0; !ierr && (e < ne); e++) {
		for (int c = 0; c < nc; c++) {
			for (int i = 0; i < nu; i++) pot[(e * nc) + c] += cst[((size_t)c * nu) + i] * co[((size_t)i * ne) + e];
		}
	}
	free(a);
	free(cst);
	return ierr;
}

// 地板の ∫ js_i js_j dx。x = x0 + h tan(t/2) で周期関数にした台形則、点数を倍にして収束させる
static void xs_plane(const xs_t *g, int mm, int ne, const double *q, const double *co, double *w)
{
	const int nc = g->nc;
	double x0 = 0, h = 0, last = 0;
	double *js = (double *)malloc((size_t)ne * sizeof(double));
	for (int c = 0; c < nc; c++) x0 += g->x[c] / nc;
	for (int c = 0; c < nc; c++) {
		const double t = g->y[c] + fabs(g->x[c] - x0);
		if (t > h) h = t;
	}
	for (int np = 256; np <= 65536; np *= 2) {
		double tr = 0;
		memset(w, 0, (size_t)ne * ne * sizeof(double));
		for (int ip = 0; ip < np; ip++) {
			const double t = ((2 * PI * (ip + 0.5)) / np) - PI;
			const double x = x0 + (h * tan(0.5 * t)), cs = cos(0.5 * t);
			const double wt = (PI / np) * h / (cs * cs);
			memset(js, 0, (size_t)ne * sizeof(double));
			// js = (1/2π) ∂p/∂y、鏡像と合わせて 2 倍。∂(Re f)/∂y = -Im f'
			for (int c = 0; c < nc; c++) {
				const d_complex_t iz = d_inv(d_complex(x - g->x[c], -g->y[c]));
				const d_complex_t u = d_rmul(g->r[c], iz);
				for (int e = 0; e < ne; e++) js[e] += q[(e * nc) + c] * iz.i / PI;
				d_complex_t um = iz;
				for (int m = 1; m <= mm; m++) {
					um = d_mul(um, u);
					const double *cr = &co[(size_t)2 * ((c * mm) + m - 1) * ne], *ci = &cr[ne];
					for (int e = 0; e < ne; e++) js[e] += m * ((cr[e] * um.i) + (ci[e] * um.r)) / PI;
				}
			}
			for (int i = 0; i < ne; i++) {
				for (int j = 0; j < ne; j++) w[(i * ne) + j] += wt * js[i] * js[j];
			}
		}
		for (int i = 0; i < ne; i++) tr += w[(i * ne) + i];
		if (fabs(tr - last) <= 1e-12 * tr) break;
		last = tr;
	}
	free(js);
}

// 入力の幾何の検査
static const char *xs_geom(const mtl_t *e, xs_t *g)
{
	memset(g, 0, sizeof(xs_t));
	g->nc = e->n;
	for (int c = 0; c < e->n; c++) {
		g->x[c] = e->wx[3 * c];
		g->y[c] = e->wx[(3 * c) + 1];
		g->a[c] = e->wx[(3 * c) + 2];
	}
	if (e->ref == 2) {
		g->x[g->nc] = e->refp[0];
		g->y[g->nc] = e->refp[1];
		g->a[g->nc] = e->refp[2];
		g->nc++;
	}
	if (e->skin && !(e->sig > 0)) return "mtl_skin needs mtl_sigma";
	if (e->skin && (e->ref == 3) && !(e->refp[1] > 0)) return "mtl_skin needs the shield thickness (mtl_ref = shield R t)";
	g->plane = (e->ref == 1);
	g->shield = (e->ref == 3);
	g->rs = e->refp[0];
	if ((e->ncoat > 0) && (e->ncoat != e->n) && (e->ncoat != g->nc)) return "mtl_coat : one pair (outer radius, er) per wire is needed";
	for (int c = 0; c < g->nc; c++) {
		g->r[c] = g->a[c];
		g->ec[c] = 1;
		if (!(g->r[c] > 0)) return "mtl_wire / mtl_ref : radius must be > 0";
		if (g->plane && !(g->y[c] > g->r[c])) return "mtl_wire : a wire touches the ground plane (y = 0)";
		if (g->shield && !(hypot(g->x[c], g->y[c]) + g->r[c] < g->rs)) return "mtl_wire : a wire is not inside the shield";
		for (int d = 0; d < c; d++) {
			if (!(hypot(g->x[c] - g->x[d], g->y[c] - g->y[d]) > g->r[c] + g->r[d])) return "mtl_wire : wires overlap";
		}
	}
	return NULL;
}

// 被覆を付ける。被覆どうし・被覆と地板 / シールドは接してよい (tol は入力の桁の丸め)
static const char *xs_coat(const mtl_t *e, xs_t *g)
{
	const double tol = 1 - 1e-9;
	for (int c = 0; c < e->ncoat; c++) {
		if (!(e->coat[2 * c] >= g->a[c])) return "mtl_coat : outer radius must be >= the wire radius";
		if (!(e->coat[(2 * c) + 1] >= 1)) return "mtl_coat : er must be >= 1";
		g->r[c] = e->coat[2 * c];
		g->ec[c] = e->coat[(2 * c) + 1] / e->er;
	}
	for (int c = 0; c < g->nc; c++) {
		if (g->plane && !(g->y[c] >= tol * g->r[c])) return "mtl_coat : a coating crosses the ground plane (y = 0)";
		if (g->shield && !(tol * (hypot(g->x[c], g->y[c]) + g->r[c]) <= g->rs)) return "mtl_coat : a coating crosses the shield";
		for (int d = 0; d < c; d++) {
			if (!(hypot(g->x[c] - g->x[d], g->y[c] - g->y[d]) >= tol * (g->r[c] + g->r[d]))) return "mtl_coat : coatings overlap";
		}
	}
	return NULL;
}

// 電位の行列 pp [n x n] (基準導体に対する値、対称化済み) を次数 mm で解く
static int xs_pmat(const xs_t *g, int n, int mm, const double *q, double *pot, double *co, double *pp)
{
	const int nc = g->nc;
	if (xs_solve(g, mm, n, q, pot, co)) return 1;
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) pp[(i * n) + j] = pot[(i * nc) + j] - ((nc > n) ? pot[(i * nc) + n] : 0);
	}
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < i; j++) pp[(i * n) + j] = pp[(j * n) + i] = 0.5 * (pp[(i * n) + j] + pp[(j * n) + i]);
	}
	return 0;
}

// 次数を倍にしながら P が変わらなくなるまで解く。pp0 [n x n] は作業域
static const char *xs_converge(const xs_t *g, int n, const double *q, double *pot, double *co, double *pp, double *pp0, int *pmm)
{
	double del = 1;
	memset(pp0, 0, (size_t)n * n * sizeof(double));
	for (int mm = 8; ; mm *= 2) {
		if (xs_pmat(g, n, mm, q, pot, co, pp)) return "mtl_wire : singular cross-section problem";
		double mx = 0;
		del = 0;
		for (int k = 0; k < n * n; k++) {
			const double t = fabs(pp[k] - pp0[k]);
			if (t > del) del = t;
			if (fabs(pp[k]) > mx) mx = fabs(pp[k]);
			pp0[k] = pp[k];
		}
		del /= mx;
		*pmm = mm;
		if ((del <= 1e-12) || (2 * mm > XS_MAXM)) break;
	}
	return (del > 1e-7) ? "mtl_wire : conductors are too close to each other (the multipole series does not converge)" : NULL;
}

// c = 2π ε P^-1 (対称化)。pp は壊れる
static int xs_cap(int n, double er, double *pp, double *inv, double *c)
{
	for (int k = 0; k < n * n; k++) inv[k] = ((k % (n + 1)) == 0) ? 1 : 0;
	if (rsolve(n, pp, n, inv)) return 1;
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) c[(i * n) + j] = PI * EPS0 * er * (inv[(i * n) + j] + inv[(j * n) + i]);
	}
	return 0;
}

// 断面から l / c / r / rs を作る。問題があれば理由を返す (無ければ NULL)
const char *xs_matrices(mtl_t *e)
{
	const int n = e->n;
	xs_t g;
	const char *msg = xs_geom(e, &g);
	if (msg != NULL) return msg;
	const int nc = g.nc, nb = nc + g.shield;

	double *q = (double *)calloc((size_t)n * nc, sizeof(double));
	double *pot = (double *)malloc((size_t)n * nc * sizeof(double));
	double *co = (double *)malloc((size_t)2 * XS_MAXM * nb * n * sizeof(double));
	double *pp = (double *)calloc((size_t)4 * n * n, sizeof(double));
	double *inv = &pp[n * n], *w = &pp[2 * n * n], *cc = &pp[3 * n * n];
	for (int i = 0; i < n; i++) {
		q[(i * nc) + i] = 1;
		if (e->ref == 2) q[(i * nc) + n] = -1;
	}

	// 裸の断面 : L と (被覆が無ければ) C
	int mm = 8;
	msg = xs_converge(&g, n, q, pot, co, pp, w, &mm);
	if (msg == NULL) {
		for (int k = 0; k < n * n; k++) e->l[k] = MU0 / (2 * PI) * pp[k];
		if (xs_cap(n, e->er, pp, inv, e->c)) msg = "mtl_wire : singular cross-section problem";
	}

	if ((msg == NULL) && (e->sig > 0)) {
		for (int b = 0; b < nb; b++) {
			const double sg = (b < n) ? e->sig : e->sigr;
			const double t0 = (b == nc) ? e->refp[1] : 0;         // シールドの厚さ (0 = 直流抵抗なし)
			const double ks = sqrt(PI * MU0 / sg);
			const double rb = (b < nc) ? g.r[b] : g.rs;
			for (int i = 0; i < n; i++) {
				for (int j = 0; j < n; j++) {
					// シールドの電荷は -Λ
					const double qi = (b < nc) ? q[(i * nc) + b] : 1, qj = (b < nc) ? q[(j * nc) + b] : 1;
					double t = qi * qj;
					for (int m = 1; m <= mm; m++) {
						const double *cr = &co[(size_t)2 * ((b * mm) + m - 1) * n], *ci = &cr[n];
						t += 2.0 * m * m * ((cr[i] * cr[j]) + (ci[i] * ci[j]));
					}
					e->rs[(i * n) + j] += ks * t / (2 * PI * rb);
					if (b < nc) e->r[(i * n) + j] += qi * qj / (sg * PI * rb * rb);
					else if (t0 > 0) e->r[(i * n) + j] += 1 / (sg * PI * t0 * ((2 * rb) + t0));
				}
			}
		}
		if (g.plane) {
			xs_plane(&g, mm, n, q, co, w);
			for (int k = 0; k < n * n; k++) e->rs[k] += sqrt(PI * MU0 / e->sigr) * w[k];
		}
	}

	// 周波数依存の Zs の準備 (裸の断面、次数は静電界で決めたもの)
	if ((msg == NULL) && e->skin) {
		struct xskin_t *k = (struct xskin_t *)calloc(1, sizeof(struct xskin_t));
		const int nu = 2 * mm * nb;
		k->n = n;
		k->nc = nc;
		k->nb = nb;
		k->mm = mm;
		k->nu = nu;
		for (int b = 0; b < nb; b++) {
			k->a[b] = (b < nc) ? g.a[b] : g.rs;
			k->sg[b] = (b < n) ? e->sig : e->sigr;
		}
		k->ro = g.rs + e->refp[1];
		k->q = (double *)malloc((size_t)n * nc * sizeof(double));
		memcpy(k->q, q, (size_t)n * nc * sizeof(double));
		k->pot = (double *)malloc((size_t)n * nc * sizeof(double));
		k->co = (double *)malloc((size_t)nu * n * sizeof(double));
		k->mat = (double *)calloc((size_t)nu * nu, sizeof(double));
		k->cst = (double *)calloc((size_t)nc * nu, sizeof(double));
		k->w = (double *)calloc((size_t)n * n, sizeof(double));
		xs_build(&g, mm, n, q, k->pot, k->co, k->mat, k->cst);
		for (int i = 0; g.plane && (i < n * n); i++) k->w[i] = sqrt(PI * MU0 / e->sigr) * w[i];
		e->xk = k;
	}

	// 被覆込みの C と、材料ごとの tanδ を重みにした誘電損 Cd
	if ((msg == NULL) && (e->ncoat > 0)) {
		msg = xs_coat(e, &g);
		if (msg == NULL) msg = xs_converge(&g, n, q, pot, co, pp, w, &mm);
		if ((msg == NULL) && xs_cap(n, e->er, pp, inv, e->c)) msg = "mtl_wire : singular cross-section problem";
		if ((msg == NULL) && (e->tand != e->tandc)) {
			// D = ∂C/∂(ln εc) : 4 次の中心差分 (次数 mm は固定)
			const double h = 2e-3, wt[4] = {1, -8, 8, -1};
			double ec0[MTL_MAXN + 1];
			memcpy(ec0, g.ec, sizeof(ec0));
			for (int k = 0; (msg == NULL) && (k < 4); k++) {
				const double x = h * ((k < 2) ? (k - 2) : (k - 1));
				for (int c = 0; c < e->ncoat; c++) g.ec[c] = ec0[c] * exp(x);
				if (xs_pmat(&g, n, mm, q, pot, co, pp) || xs_cap(n, e->er, pp, inv, w)) msg = "mtl_wire : singular cross-section problem";
				for (int i = 0; i < n * n; i++) cc[i] += wt[k] * w[i] / (12 * h);
			}
		}
		for (int i = 0; i < n * n; i++) e->cd[i] = (e->tand * e->c[i]) + ((e->tandc - e->tand) * cc[i]);
	}

	// 導体の間が完全に遮られていると 0 になるべき非対角が丸めで正になる
	for (int i = 0; (msg == NULL) && (i < n); i++) {
		for (int j = 0; j < n; j++) {
			if ((i != j) && (e->c[(i * n) + j] > 0) && (e->c[(i * n) + j] < 1e-9 * e->c[(i * n) + i])) e->c[(i * n) + j] = 0;
		}
	}
	free(q);
	free(pot);
	free(co);
	free(pp);
	return msg;
}

// 周波数 f の直列インピーダンス行列 Zs [n x n] (単位長さあたり)
void xs_zs(const struct xskin_t *k, double f, d_complex_t *zs)
{
	const int n = k->n, nc = k->nc, mm = k->mm, nu = k->nu;
	const double om = 2 * PI * f, wl = om * MU0 / (2 * PI);
	d_complex_t *a = (d_complex_t *)malloc((size_t)nu * nu * sizeof(d_complex_t));
	d_complex_t *x = (d_complex_t *)malloc((size_t)nu * sizeof(d_complex_t));
	d_complex_t *gam = (d_complex_t *)malloc((size_t)mm * k->nb * sizeof(d_complex_t));
	int *piv = (int *)malloc((size_t)nu * sizeof(int));
	d_complex_t zi[MTL_MAXN + 2], pt[MTL_MAXN + 1];

	for (int b = 0; b < k->nb; b++) {
		if (b < nc) {
			refl_core(k->a[b], k->sg[b], f, mm, &gam[b * mm]);
			zi[b] = zint_core(k->a[b], k->sg[b], f);
		}
		else {
			refl_tube(k->a[b], k->ro, k->sg[b], f, mm, &gam[b * mm]);
			zi[b] = zint_tube(k->a[b], k->ro, k->sg[b], f);
		}
	}
	for (int i = 0; i < nu; i++) {
		for (int j = 0; j < nu; j++) a[((size_t)i * nu) + j] = d_rmul(k->mat[((size_t)i * nu) + j], gam[i / 2]);
		a[((size_t)i * nu) + i] = d_add(a[((size_t)i * nu) + i], d_complex(1, 0));
	}
	lu_decomp(nu, a, piv);
	for (int i = 0; i < n; i++) {
		for (int u = 0; u < nu; u++) x[u] = d_rmul(k->co[((size_t)u * n) + i], gam[u / 2]);
		lu_solve(nu, a, piv, x);
		for (int c = 0; c < nc; c++) {
			pt[c] = d_complex(k->pot[(i * nc) + c], 0);
			for (int u = 0; u < nu; u++) pt[c] = d_add(pt[c], d_rmul(k->cst[((size_t)c * nu) + u], x[u]));
		}
		for (int j = 0; j < n; j++) {
			d_complex_t p = pt[j], z = d_complex(0, 0);
			if (nc > n) p = d_sub(p, pt[n]);
			for (int b = 0; b < k->nb; b++) {
				z = d_add(z, d_rmul((b < nc) ? (k->q[(i * nc) + b] * k->q[(j * nc) + b]) : 1, zi[b]));
			}
			const double rp = sqrt(f) * k->w[(i * n) + j];
			zs[(i * n) + j] = d_add(z, d_complex(rp - (wl * p.i), rp + (wl * p.r)));
		}
	}
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < i; j++) {
			zs[(i * n) + j] = zs[(j * n) + i] = d_rmul(0.5, d_add(zs[(i * n) + j], zs[(j * n) + i]));
		}
	}
	free(a);
	free(x);
	free(gam);
	free(piv);
}

void xs_free(struct xskin_t *k)
{
	if (k == NULL) return;
	free(k->q);
	free(k->pot);
	free(k->co);
	free(k->mat);
	free(k->cst);
	free(k->w);
	free(k);
}
