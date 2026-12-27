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

層が複数あれば g の代わりに Y = ε ρ (∂φ/∂ρ)/(k φ) を内側から外へ伝える : 外半径 b の層で
Y(b) = ε_l (Y + ε_l t)/(ε_l + Y t)、t = (1 - s)/(1 + s)、Γ = (Y - ε)/(Y + ε) (1 層なら上と同じ)。
導体の電位には Σ_層 λ (ε/ε_l) ln(b/a) を足す。裸の線は Γ = 1。磁界には効かないので L と Rs は裸の断面で
解き、C だけを被覆込みで解く (L C はもう単位行列の定数倍ではない)。
誘電損は C の斉次性 Σ_i ε_i ∂C/∂ε_i = C を使い、材料ごとの tanδ の重み付きの和
  Cd = tanδ C + Σ_層 (tanδ_l - tanδ) D_l,   D_l = Σ_線 ε_l ∂C/∂ε_l        (G = ω Cd)

周波数依存の厳密な Zs (mtl_skin = 1) : L + R + Rs sqrt(f) に分けず、円柱導体の中の渦電流も解く。
横磁界の高調波 k に対する反射係数を 1 から Γ_k(f) = I_{k+1}(κa)/I_{k-1}(κa) (skin.c) に替えると

  Zs_ij = jω μ0/(2π) P_ij(f) + Σ_導体 q_i q_j Zint(f)      (Zint = 孤立した円柱の内部インピーダンス)

P(f) は複素数になり、近接効果の損失は虚部に入る。連立方程式の実の係数は周波数に依らないので 1 回だけ
作り、行に Γ_k(f) を掛けて周波数ごとに解く。

地板 (mtl_skin = 1) は半無限の導体とする。線の作る磁界を x 方向のフーリエ成分 e^{-jux + uy} に分けると、
地表での反射係数は -ρ(u)、ρ = (s - u)/(s + u)、s = sqrt(u^2 + jω μ0 σ) (σ = ∞ で ρ = 1 = 完全な鏡像)。
鏡像の展開に出る 1/D^n (D = z_c - conj(z_d)、Im D > 0) と ln|D| をそれぞれ

  1/D^n  ->  1/D^n + (-j)^n/(n-1)! ∫ u^{n-1} (ρ - 1) e^{juD} du
  ln D   ->  ln D + 2 ∫ e^{juD}/(u + s) du                (Carson の積分)

に替える。空間の複素数と時間の複素数は別物なので、ρ の実部と虚部を分けて実の係数行列を 2 枚作る。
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
	int    nl;                    // 被覆の層の数
	double lb[MTL_MAXLAY][MTL_MAXN + 1];  // 層の外半径 (内側から)
	double le[MTL_MAXLAY][MTL_MAXN + 1];  // 層の比誘電率 / 周りの比誘電率
} xs_t;

// mtl_skin = 1 で周波数ごとに使うもの
struct xskin_t {
	int    n, nc, nb, mm, nu;     // 信号導体、円、円 + シールド、次数、実の未知数 2 mm nb
	double a[MTL_MAXN + 2];       // 半径 (シールドは内半径)
	double sg[MTL_MAXN + 2];      // 導電率
	double ro;                    // シールドの外半径
	int    plane;                 // 1 = 地板 (導電率 sgp の半無限の導体)
	double sgp, x[MTL_MAXN + 1], y[MTL_MAXN + 1];
	double *q, *pot, *co, *mat, *cst;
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
						double t = 0, b0 = g->a[c];
						for (int l = 0; l < g->nl; l++) {
							t += log(g->lb[l][c] / b0) / g->le[l][c];
							b0 = g->lb[l][c];
						}
						pot[(e * nc) + c] -= q[(e * nc) + c] * (log(g->r[c]) - t);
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
			// 層を内側から : Y = ε ρ (∂φ/∂ρ)/(k φ)。導体の表面 (φ = 0) は Y = ∞ (eg < 0 で表す)
			double eg = -1, b0 = g->a[c];
			for (int l = 0; l < g->nl; l++) {
				if (g->lb[l][c] == b0) continue;
				const double s = pow(b0 / g->lb[l][c], 2 * k), ec = g->le[l][c];
				if (eg < 0) eg = ec * (1 + s) / (1 - s);
				else {
					const double t = (1 - s) / (1 + s);
					eg = ec * (eg + (ec * t)) / (ec + (eg * t));
				}
				b0 = g->lb[l][c];
			}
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
	g->nl = e->nlay;
	for (int l = 0; l < g->nl; l++) {
		for (int c = 0; c < g->nc; c++) {
			// 基準の丸線の組を省いたら裸
			g->lb[l][c] = (c < e->ncoat) ? e->coat[l][2 * c] : g->a[c];
			g->le[l][c] = (c < e->ncoat) ? (e->coat[l][(2 * c) + 1] / e->er) : 1;
			if (!(g->lb[l][c] >= g->r[c])) return "mtl_coat : outer radius must be >= the wire radius (or the layer inside)";
			if ((c < e->ncoat) && !(e->coat[l][(2 * c) + 1] >= 1)) return "mtl_coat : er must be >= 1";
			g->r[c] = g->lb[l][c];
		}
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
		k->plane = g.plane;
		k->sgp = e->sigr;
		for (int b = 0; b < nc; b++) {
			k->x[b] = g.x[b];
			k->y[b] = g.y[b];
		}
		xs_build(&g, mm, n, q, k->pot, k->co, k->mat, k->cst);
		e->xk = k;
	}

	// 被覆込みの C と、材料ごとの tanδ を重みにした誘電損 Cd
	if ((msg == NULL) && (e->ncoat > 0)) {
		msg = xs_coat(e, &g);
		if (msg == NULL) msg = xs_converge(&g, n, q, pot, co, pp, w, &mm);
		if ((msg == NULL) && xs_cap(n, e->er, pp, inv, e->c)) msg = "mtl_wire : singular cross-section problem";
		for (int i = 0; i < n * n; i++) e->cd[i] = e->tand * e->c[i];
		for (int l = 0; (msg == NULL) && (l < g.nl); l++) {
			if (e->tandl[l] == e->tand) continue;
			// D = ∂C/∂(ln ε_層) : 4 次の中心差分 (次数 mm は固定)
			const double h = 2e-3, wt[4] = {1, -8, 8, -1};
			double ec0[MTL_MAXN + 1];
			memcpy(ec0, g.le[l], sizeof(ec0));
			memset(cc, 0, (size_t)n * n * sizeof(double));
			for (int k = 0; (msg == NULL) && (k < 4); k++) {
				const double x = h * ((k < 2) ? (k - 2) : (k - 1));
				for (int c = 0; c < e->ncoat; c++) g.le[l][c] = ec0[c] * exp(x);
				if (xs_pmat(&g, n, mm, q, pot, co, pp) || xs_cap(n, e->er, pp, inv, w)) msg = "mtl_wire : singular cross-section problem";
				for (int i = 0; i < n * n; i++) cc[i] += wt[k] * w[i] / (12 * h);
			}
			memcpy(g.le[l], ec0, sizeof(ec0));
			for (int i = 0; i < n * n; i++) e->cd[i] += (e->tandl[l] - e->tand) * cc[i];
		}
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

/*
断面が矩形の導体 (mtl_bar) の L / C / R / Rs

各辺を要素に分け、要素ごとに一定の線電荷密度 σ で、中点の電位 p = -Σ σ ∫ ln r dl が導体ごとに一定になる
ように解く (地板は鏡像、角線の基準は電荷 -1)。角の電荷密度は d^{-1/3} (外角 270 度) で発散するので、
要素の端を角に向かって 5 乗で寄せる。

Rs の ∮ js^2 dl は、要素の平均電荷密度の 2 乗だけだと角の近くで小さく出る。角からの距離 d1 - d2 の要素で
密度が d^{-1/3} に従うときの比

  (∫ d^{-2/3} dd) (d2 - d1)/(∫ d^{-1/3} dd)^2 = (4/3) (d2^{1/3} - d1^{1/3})(d2 - d1)/(d2^{2/3} - d1^{2/3})^2

を掛けて直す (角に接する要素で 4/3、離れると 1)。残る誤差は角の近くの要素から来て、要素数の -5/3 乗
(寄せ方 5 × 特異性の積分 1/3) で減るので、要素数 ns と ns/2 の結果から補外する。

基板 (mtl_sub、厚さ h、比誘電率 εs、上の媒質は εu) の上の線電荷の電位は、波数領域の反射係数

  R = (K - e^{-2βh})/(1 - K e^{-2βh}) = K - (1 - K^2) Σ_{n>=1} K^{n-1} e^{-2nβh},   K = (εu - εs)/(εu + εs)

の各項を高さ 2h - 2nh - y' の鏡像と読んで足す (係数の和は -1 = 地板で電荷が閉じる)。C だけに効かせ、L と Rs は
基板の無い断面で解く。誘電損は Cd = tanδu (C - D) + tanδs D、D = εs ∂C/∂εs (C は ε の 1 次同次式)。
*/
#define BAR_MAXIMG 400          // 基板の鏡像の数の上限

typedef struct {
	double x1, y1, x2, y2, len;
	double k;                     // js^2 の補正
	int    c;                     // 導体
} bel_t;

// -∫ ln r dl (要素 b の上の一定の密度)。点 (x, y)
static double bel_pot(const bel_t *b, double x, double y)
{
	const double tx = (b->x2 - b->x1) / b->len, ty = (b->y2 - b->y1) / b->len;
	const double u1 = ((b->x1 - x) * tx) + ((b->y1 - y) * ty), u2 = u1 + b->len;
	const double h = fabs(((b->x1 - x) * ty) - ((b->y1 - y) * tx));
	const double r1 = (u1 * u1) + (h * h), r2 = (u2 * u2) + (h * h);
	double t = b->len;
	if (r2 > 0) t -= 0.5 * u2 * log(r2);
	if (r1 > 0) t += 0.5 * u1 * log(r1);
	if (h > 0) t -= h * (atan(u2 / h) - atan(u1 / h));
	return t;
}

// 角線の辺の要素 (4 ns nc 個)
static void bar_mesh(const mtl_t *e, int nc, int ns, bel_t *b)
{
	for (int c = 0, m = 0; c < nc; c++) {
		const double *q = &e->bx[4 * c];
		const double hx[4] = {-0.5, 0.5, 0.5, -0.5}, hy[4] = {-0.5, -0.5, 0.5, 0.5};
		for (int s = 0; s < 4; s++) {
			const double ax = q[0] + (hx[s] * q[2]), ay = q[1] + (hy[s] * q[3]);
			const double dx = (hx[(s + 1) % 4] - hx[s]) * q[2], dy = (hy[(s + 1) % 4] - hy[s]) * q[3];
			const double ls = fabs(dx) + fabs(dy);
			for (int k = 0; k < ns; k++, m++) {
				// 近い方の角からの距離 (辺の長さを 1 とする)
				const int k1 = (k < ns / 2) ? k : (ns - 1 - k);
				const double d1 = 0.5 * pow(k1 / (0.5 * ns), 5), d2 = 0.5 * pow((k1 + 1) / (0.5 * ns), 5);
				const double t1 = (k < ns / 2) ? d1 : (1 - d2), t2 = (k < ns / 2) ? d2 : (1 - d1);
				const double w = cbrt(d2) * cbrt(d2) - cbrt(d1) * cbrt(d1);
				b[m].x1 = ax + (t1 * dx);
				b[m].y1 = ay + (t1 * dy);
				b[m].x2 = ax + (t2 * dx);
				b[m].y2 = ay + (t2 * dy);
				b[m].len = (d2 - d1) * ls;
				b[m].k = (4.0 / 3) * (cbrt(d2) - cbrt(d1)) * (d2 - d1) / (w * w);
				b[m].c = c;
			}
		}
	}
}

// 1 辺 ns 要素で電位の行列 pp と Rs の行列 rs を求める
// es > 0 なら基板 (比誘電率 es) の上の電位だけを求める (rs は使わない)
static int bar_solve(const mtl_t *e, int ns, double es, double *pp, double *rs)
{
	double kc[BAR_MAXIMG + 1];
	int nim = 0;
	if (es > 0) {
		const double kr = (e->er - es) / (e->er + es);
		double t = 1 - (kr * kr), rest = 1 + kr;     // rest = 残りの係数の和
		kc[0] = -kr;
		while (nim < BAR_MAXIMG) {
			kc[++nim] = t;
			rest -= t;
			t *= kr;
			if (fabs(rest) < 1e-8) break;
		}
		kc[nim] += rest;
	}
	const int n = e->n, nc = n + (e->ref == 4), pl = (e->ref == 1);
	const int nb = 4 * ns * nc, nu = nb + nc;
	bel_t *b = (bel_t *)malloc((size_t)nb * sizeof(bel_t));
	bar_mesh(e, nc, ns, b);
	double *a = (double *)calloc((size_t)nu * nu, sizeof(double));
	double *x = (double *)calloc((size_t)nu * n, sizeof(double));
	int err = 0;
	// 未知数 : 要素の電荷 (密度 x 長さ) と導体の電位
	for (int i = 0; i < nb; i++) {
		const double xm = 0.5 * (b[i].x1 + b[i].x2), ym = 0.5 * (b[i].y1 + b[i].y2);
		double *ai = &a[(size_t)i * nu];
		for (int j = 0; j < nb; j++) {
			ai[j] = bel_pot(&b[j], xm, ym) / b[j].len;
			if (es > 0) {
				for (int m = 0; m <= nim; m++) {
					const double yo = (2 * e->sub[0][0] * (1 - m)) - ym;
					const double dy = 0.5 * (b[j].y1 + b[j].y2) - yo;
					if (kc[m] == 0) continue;
					if (dy < 8 * b[j].len) ai[j] -= kc[m] * bel_pot(&b[j], xm, yo) / b[j].len;
					else {
						// 遠い鏡像は 2 点の Gauss 求積
						const double g = 0.5 / sqrt(3);
						const double x1 = ((0.5 - g) * b[j].x1) + ((0.5 + g) * b[j].x2) - xm, y1 = ((0.5 - g) * b[j].y1) + ((0.5 + g) * b[j].y2) - yo;
						const double x2 = ((0.5 + g) * b[j].x1) + ((0.5 - g) * b[j].x2) - xm, y2 = ((0.5 + g) * b[j].y1) + ((0.5 - g) * b[j].y2) - yo;
						ai[j] += kc[m] * 0.25 * log(((x1 * x1) + (y1 * y1)) * ((x2 * x2) + (y2 * y2)));
					}
				}
			}
			else if (pl) ai[j] -= bel_pot(&b[j], xm, -ym) / b[j].len;
		}
		ai[nb + b[i].c] = -1;
		a[((size_t)(nb + b[i].c) * nu) + i] = 1;
	}
	for (int j = 0; j < n; j++) {
		x[((size_t)(nb + j) * n) + j] = 1;
		if (!pl) x[((size_t)(nb + n) * n) + j] = -1;
	}
	if (rsolve(nu, a, n, x)) err = 1;
	for (int i = 0; !err && (i < n); i++) {
		for (int j = 0; j < n; j++) {
			pp[(i * n) + j] = x[((size_t)(nb + i) * n) + j] - (pl ? 0 : x[((size_t)(nb + n) * n) + j]);
		}
	}
	for (int i = 0; !err && (i < n); i++) {
		for (int j = 0; j <= i; j++) {
			pp[(i * n) + j] = pp[(j * n) + i] = 0.5 * (pp[(i * n) + j] + pp[(j * n) + i]);
		}
	}
	if (!err && (rs != NULL) && (e->sig > 0)) {
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < n; j++) {
				double t = 0;
				for (int m = 0; m < nb; m++) {
					const double ks = sqrt(PI * MU0 / ((b[m].c < n) ? e->sig : e->sigr));
					t += ks * b[m].k * x[((size_t)m * n) + i] * x[((size_t)m * n) + j] / b[m].len;
				}
				if (pl) {
					// 地板 : 高さ y1、y2 の線電流の対の ∫ js1 js2 dx = (y1 + y2)/(π (dx^2 + (y1 + y2)^2))
					double u = 0;
					for (int m = 0; m < nb; m++) {
						const double xm = 0.5 * (b[m].x1 + b[m].x2), ym = 0.5 * (b[m].y1 + b[m].y2);
						for (int k = 0; k < nb; k++) {
							const double dx = xm - (0.5 * (b[k].x1 + b[k].x2)), h = ym + (0.5 * (b[k].y1 + b[k].y2));
							u += x[((size_t)m * n) + i] * x[((size_t)k * n) + j] * h / ((dx * dx) + (h * h));
						}
					}
					t += sqrt(PI * MU0 / e->sigr) * u / PI;
				}
				rs[(i * n) + j] = t;
			}
		}
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < i; j++) rs[(i * n) + j] = rs[(j * n) + i] = 0.5 * (rs[(i * n) + j] + rs[(j * n) + i]);
		}
	}
	free(b);
	free(a);
	free(x);
	return err;
}

/*
層が複数か、層の中に配線があるときの C : 導体の全電荷 (自由 + 分極) と界面の分極電荷を未知数にする

  導体   : 電位 = V_c
  界面   : (εa - εb) E_y(両側の平均) + (εa + εb) σ/(2 ε0) = 0    (a = 上、b = 下)

自由電荷は導体の外側の E_n = σ/ε0 に接する媒質の ε を掛けたもの。地板は鏡像。界面の要素は最も近い配線の角までの
距離に比例させ (遠方は等比級数)、分極電荷が 1/x^2 で減るので配線の広がりの 1e5 倍で打ち切る。
*/
#define LAY_SMIN 1e-5           // 界面の要素の最小の長さ (配線の寸法比)

// 高さ y の点の媒質 (up = 1 : 界面の上なら上の層)
static double lay_eps(const mtl_t *e, const double *es, double y, int up)
{
	double top = 0;
	for (int l = 0; l < e->nsub; l++) {
		top += e->sub[l][0];
		if (y < top * (1 + (up ? -1e-7 : 1e-7))) return es[l];
	}
	return e->er;
}

// 要素 b の一様な密度による E_y (2π ε0 倍)。界面の上の要素自身は主値 0
static double bel_ey(const bel_t *b, double x, double y)
{
	const double tx = (b->x2 - b->x1) / b->len, ty = (b->y2 - b->y1) / b->len;
	const double u1 = ((x - b->x1) * tx) + ((y - b->y1) * ty), u2 = u1 - b->len;
	const double h = ((y - b->y1) * tx) - ((x - b->x1) * ty);      // 法線 (-ty, tx) の側の高さ
	const double et = 0.5 * log(((u1 * u1) + (h * h)) / ((u2 * u2) + (h * h)));
	const double en = (fabs(h) > 1e-9 * b->len) ? (atan(u1 / h) - atan(u2 / h)) : 0;
	return (et * ty) + (en * tx);
}

// 界面 y = yi の要素を作る (b == NULL なら数えるだけ)。配線の面と重なる区間は除く
static int lay_mesh(const mtl_t *e, double yi, double fac, bel_t *b)
{
	double x0 = 1e300, x1 = -1e300, dm = 0;
	for (int c = 0; c < e->n; c++) {
		const double *q = &e->bx[4 * c];
		x0 = fmin(x0, q[0] - (0.5 * q[2]));
		x1 = fmax(x1, q[0] + (0.5 * q[2]));
		dm = fmax(dm, fmax(q[2], q[3]));
	}
	const double w = 1e5 * ((x1 - x0) + yi + dm), tol = 1e-9 * (dm + yi);
	const double xe = x1 + w;
	double x = x0 - w;
	int m = 0;
	while (x < xe - tol) {
		double lim = xe, dist = 1e300;
		int skip = 0;
		for (int c = 0; c < e->n; c++) {
			const double *q = &e->bx[4 * c];
			const double xa = q[0] - (0.5 * q[2]), xb = q[0] + (0.5 * q[2]);
			const double dy = fmin(fabs(q[1] - (0.5 * q[3]) - yi), fabs(q[1] + (0.5 * q[3]) - yi));
			const int touch = (dy < tol);
			if (touch && (x > xa - tol) && (x < xb - tol)) {
				x = xb;
				skip = 1;
				break;
			}
			if (touch && (xa > x) && (xa < lim)) lim = xa;
			const double d1 = hypot(x - xa, dy), d2 = hypot(x - xb, dy);
			dist = fmin(dist, fmin(d1, d2));
			if ((x > xa) && (x < xb)) dist = fmin(dist, dy);
		}
		if (skip) continue;
		// 近づく向きでも離れる向きでも、要素の長さは角までの距離の fac 倍
		double h = fmax(fac * dist, LAY_SMIN * dm);
		if (x + (1.5 * h) > lim) h = lim - x;
		if (b != NULL) {
			b[m].x1 = x;
			b[m].x2 = x + h;
			b[m].y1 = b[m].y2 = yi;
			b[m].len = h;
			b[m].k = 0;
			b[m].c = -1;
		}
		m++;
		x += h;
	}
	return m;
}

static int lay_cap(const mtl_t *e, int ns, const double *es, double *c)
{
	const int n = e->n, nb = 4 * ns * n;
	const double fac = 6.0 / ns;
	int nu = nb;
	double top = 0;
	for (int l = 0; l < e->nsub; l++) {
		top += e->sub[l][0];
		nu += lay_mesh(e, top, fac, NULL);
	}
	bel_t *b = (bel_t *)malloc((size_t)nu * sizeof(bel_t));
	double *a = (double *)malloc((size_t)nu * nu * sizeof(double));
	double *x = (double *)calloc((size_t)nu * n, sizeof(double));
	if ((b == NULL) || (a == NULL) || (x == NULL)) {
		free(b);
		free(a);
		free(x);
		return 1;
	}
	bar_mesh(e, n, ns, b);
	top = 0;
	for (int l = 0, m = nb; l < e->nsub; l++) {
		top += e->sub[l][0];
		m += lay_mesh(e, top, fac, &b[m]);
	}
	for (int i = 0; i < nu; i++) {
		const double xm = 0.5 * (b[i].x1 + b[i].x2), ym = 0.5 * (b[i].y1 + b[i].y2);
		double *ai = &a[(size_t)i * nu];
		if (i < nb) {
			for (int j = 0; j < nu; j++) ai[j] = (bel_pot(&b[j], xm, ym) - bel_pot(&b[j], xm, -ym)) / b[j].len;
			x[((size_t)i * n) + b[i].c] = 1;
		}
		else {
			const double ea = lay_eps(e, es, ym, 1), eb = lay_eps(e, es, ym * (1 - 1e-6), 1);
			const double k = (ea - eb) / (ea + eb);
			// 鏡像の E_y : 源を y -> -y、電荷 -1 = 観測点を写した E_y (符号は + になる)
			for (int j = 0; j < nu; j++) ai[j] = k * (bel_ey(&b[j], xm, ym) + bel_ey(&b[j], xm, -ym)) / b[j].len;
			ai[i] += PI / b[i].len;
		}
	}
	const int err = rsolve(nu, a, n, x);
	for (int k = 0; k < n * n; k++) c[k] = 0;
	for (int i = 0; !err && (i < nb); i++) {
		const double ym = 0.5 * (b[i].y1 + b[i].y2);
		const int up = (ym > e->bx[(4 * b[i].c) + 1]);
		const double ep = lay_eps(e, es, ym, up);
		for (int j = 0; j < n; j++) {
			const double t = PI * EPS0 * ep * x[((size_t)i * n) + j];
			c[(b[i].c * n) + j] += t;
			c[(j * n) + b[i].c] += t;
		}
	}
	free(b);
	free(a);
	free(x);
	return err;
}

// 基板込みの C。1 層で配線がその上なら鏡像の級数、それ以外は界面の電荷
static int sub_cap(const mtl_t *e, int buried, int ns, const double *es, double *pp, double *w, double *c)
{
	if (buried) return lay_cap(e, ns, es, c);

	return bar_solve(e, ns, es[0], pp, NULL) || xs_cap(e->n, e->er, pp, w, c);
}

const char *xs_bars(mtl_t *e)
{
	const int n = e->n, nc = n + (e->ref == 4), pl = (e->ref == 1);
	int buried = (e->nsub > 1);             // 1 = 層が複数か、層の中の配線 (lay_cap)
	for (int c = 0; c < nc; c++) {
		const double *b = &e->bx[4 * c];
		if (!(b[2] > 0) || !(b[3] > 0)) return "mtl_bar / mtl_ref : width and thickness must be > 0";
		if (pl && !(b[1] > 0.5 * b[3])) return "mtl_bar : a bar touches the ground plane (y = 0)";
		double top = 0;
		for (int l = 0; l < e->nsub; l++) {
			top += e->sub[l][0];
			if ((b[1] - (0.5 * b[3]) < top * (1 - 1e-9)) && (b[1] + (0.5 * b[3]) > top * (1 + 1e-9))) return "mtl_bar : a bar crosses the boundary of a layer (mtl_sub)";
			if (b[1] - (0.5 * b[3]) < top * (1 - 1e-9)) buried = 1;
		}
		for (int d = 0; d < c; d++) {
			const double *a = &e->bx[4 * d];
			if ((fabs(a[0] - b[0]) < 0.5 * (1 + 1e-9) * (a[2] + b[2])) && (fabs(a[1] - b[1]) < 0.5 * (1 + 1e-9) * (a[3] + b[3]))) return "mtl_bar : bars overlap";
		}
	}
	// 1 辺の要素数 (4 の倍数)。導体が多いときは減らして連立方程式を 1300 元以下にする
	int ns = 4 * (80 / nc);
	if (ns > 80) ns = 80;
	double *pp = (double *)malloc((size_t)3 * n * n * sizeof(double));
	double *w = &pp[n * n], *rs2 = &pp[2 * n * n];
	const char *msg = NULL;
	if (bar_solve(e, ns / 2, 0, w, rs2) || bar_solve(e, ns, 0, pp, e->rs)) msg = "mtl_bar : singular cross-section problem";
	for (int k = 0; (msg == NULL) && (k < n * n); k++) {
		e->l[k] = MU0 / (2 * PI) * pp[k];
		if (e->sig > 0) {
			e->rs[k] += (e->rs[k] - rs2[k]) / (pow(2, 5.0 / 3) - 1);
			if (!pl) e->r[k] = 1 / (e->sigr * e->bx[(4 * n) + 2] * e->bx[(4 * n) + 3]);
			if ((k % (n + 1)) == 0) e->r[k] += 1 / (e->sig * e->bx[(4 * (k / n)) + 2] * e->bx[(4 * (k / n)) + 3]);
		}
	}
	if ((msg == NULL) && (e->nsub == 0) && xs_cap(n, e->er, pp, w, e->c)) msg = "mtl_bar : singular cross-section problem";
	if ((msg == NULL) && (e->nsub > 0)) {
		// 基板込みの C と、層ごとの εs の中心差分から誘電損の重み
		const double h = 1e-3;
		double es[MTL_MAXSUB];
		int loss = (e->tand > 0);
		for (int l = 0; l < e->nsub; l++) {
			es[l] = e->sub[l][1];
			if (e->sub[l][2] > 0) loss = 1;
		}
		if (sub_cap(e, buried, ns, es, pp, w, e->c)) msg = "mtl_bar : singular cross-section problem";
		for (int k = 0; k < n * n; k++) e->cd[k] = e->tand * e->c[k];
		double *cp = (double *)malloc((size_t)2 * n * n * sizeof(double));
		for (int l = 0; loss && (l < e->nsub); l++) {
			if (e->sub[l][2] == e->tand) continue;
			for (int m = 0; m < 2; m++) {
				es[l] = e->sub[l][1] * (m ? (1 + h) : (1 - h));
				if (sub_cap(e, buried, ns / 2, es, pp, w, &cp[m * n * n])) msg = "mtl_bar : singular cross-section problem";
			}
			es[l] = e->sub[l][1];
			for (int k = 0; (msg == NULL) && (k < n * n); k++) e->cd[k] += (e->sub[l][2] - e->tand) * (cp[(n * n) + k] - cp[k]) / (2 * h);
		}
		free(cp);
	}
	for (int i = 0; (msg == NULL) && (i < n); i++) {
		for (int j = 0; j < n; j++) {
			if ((i != j) && (e->c[(i * n) + j] > 0) && (e->c[(i * n) + j] < 1e-6 * e->c[(i * n) + i])) e->c[(i * n) + j] = 0;
		}
	}
	free(pp);
	return msg;
}

// Gauss-Legendre 8 点 (正の側の 4 点)
static const double GLX[4] = {0.18343464249564980, 0.52553240991632899, 0.79666647741362674, 0.96028985649753623};
static const double GLW[4] = {0.36268378337836198, 0.31370664587788729, 0.22238103445337447, 0.10122853629037626};

/*
地板の導電率が有限なことによる補正の積分。D = (dx, h)、h > 0、正規化した変数 v = u h で

  g[0] = 2 h ∫ e^{juD}/(v + s h) dv/h,   g[n] = (-j)^n/(n-1)! ∫ v^{n-1} (ρ - 1) e^{juD} dv    (n = 1 .. nmax)

gr / gi は時間の複素数の実部 / 虚部 (どちらも空間の複素数)。被積分関数は v ~ |k| h (k^2 = jω μ0 σ) で
曲がるので 0 の近くは幾何級数の区間、その先は振動 e^{ju dx} を分解する等間隔の区間にする。
*/
static void plane_int(double dx, double h, double k2, int nmax, d_complex_t *gr, d_complex_t *gi)
{
	const double ph = dx / h, kh = k2 * h * h;
	const double vmax = nmax + (10 * sqrt((double)nmax)) + 40;
	const double dv = 1.5 / sqrt(1 + (ph * ph));
	for (int n = 0; n <= nmax; n++) gr[n] = gi[n] = d_complex(0, 0);
	double v0 = 0, v1 = 1e-3 * fmin(fmin(1, sqrt(kh)), dv);
	while (v0 < vmax) {
		const double hw = 0.5 * (v1 - v0), vc = 0.5 * (v1 + v0);
		for (int ip = 0; ip < 8; ip++) {
			const double v = vc + (((ip < 4) ? 1 : -1) * hw * GLX[ip % 4]), wt = hw * GLW[ip % 4];
			// t = 1/(v + sqrt(v^2 + j kh))、ρ - 1 = -2 v t
			const double m = hypot(v * v, kh);
			const double sr = sqrt(0.5 * (m + (v * v))), si = 0.5 * kh / sr;
			const d_complex_t t = d_inv(d_complex(v + sr, si));
			const double e = wt * exp(-v);
			d_complex_t p = d_complex(e * cos(v * ph), e * sin(v * ph));      // e^{juD} の重み付き
			gr[0] = d_add(gr[0], d_rmul(2 * t.r, p));
			gi[0] = d_add(gi[0], d_rmul(2 * t.i, p));
			for (int n = 1; n <= nmax; n++) {
				if (n > 1) p = d_rmul(v / (n - 1), p);
				p = d_complex(p.i, -p.r);        // x (-j)
				gr[n] = d_add(gr[n], d_rmul(-2 * v * t.r, p));
				gi[n] = d_add(gi[n], d_rmul(-2 * v * t.i, p));
			}
		}
		v0 = v1;
		v1 = v0 + fmin(v0, dv);
	}
}

/*
地板の補正を係数に足す。xs_build の鏡像の項 (sg = -1) と同じ並びで、w^m v^k = (r_d/D)^m (-r_c/D)^k を
(r_d/h)^m (-r_c/h)^k g[m + k] に替えたもの。mr / cr / qr / pr は時間の実部、mi / ci / qi / pi は虚部
*/
static void plane_add(const struct xskin_t *k, double f, double *const m2[2], double *const c2[2], double *const q2[2], double *const p2[2])
{
	const int n = k->n, nc = k->nc, mm = k->mm, nu = k->nu;
	const double k2 = 2 * PI * f * MU0 * k->sgp;
	d_complex_t *g0 = (d_complex_t *)malloc((size_t)2 * ((2 * mm) + 1) * sizeof(d_complex_t));
	for (int c = 0; c < nc; c++) {
		for (int d = 0; d < nc; d++) {
			const double h = k->y[c] + k->y[d];
			plane_int(k->x[c] - k->x[d], h, k2, 2 * mm, g0, &g0[(2 * mm) + 1]);
			for (int s = 0; s < 2; s++) {
				const d_complex_t *g = &g0[s * ((2 * mm) + 1)];
				for (int e = 0; e < n; e++) p2[s][(e * nc) + c] += k->q[(e * nc) + d] * g[0].r;
				double v = 1;
				for (int kk = 1; kk <= mm; kk++) {
					v *= -k->a[c] / h;
					const int row = 2 * ((c * mm) + kk - 1);
					for (int e = 0; e < n; e++) {
						const double lk = -k->q[(e * nc) + d] * v / kk;
						q2[s][((size_t)row * n) + e] -= lk * g[kk].r;
						q2[s][((size_t)(row + 1) * n) + e] += lk * g[kk].i;
					}
				}
				double w = -1;
				for (int m = 1; m <= mm; m++) {
					w *= k->a[d] / h;
					const int col = (d * mm) + m - 1;
					c2[s][((size_t)c * nu) + (2 * col)] += w * g[m].r;
					c2[s][((size_t)c * nu) + (2 * col) + 1] += w * g[m].i;
					double t = w;
					for (int kk = 1; kk <= mm; kk++) {
						t *= -(double)(m + kk - 1) / kk * k->a[c] / h;
						addt(m2[s], nu, (c * mm) + kk - 1, col, d_rmul(t, g[m + kk]), 1);
					}
				}
			}
		}
	}
	free(g0);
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
	// 地板の補正 [0] = 時間の実部、[1] = 虚部 (地板が無ければ 0 のまま)
	const size_t sm = (size_t)nu * nu, sc = (size_t)nc * nu, sq = (size_t)nu * n, sp = (size_t)n * nc;
	double *ex = (double *)calloc(2 * (sm + sc + sq + sp), sizeof(double));
	double *const m2[2] = {ex, &ex[sm]};
	double *const c2[2] = {&ex[2 * sm], &ex[(2 * sm) + sc]};
	double *const q2[2] = {&ex[2 * (sm + sc)], &ex[(2 * (sm + sc)) + sq]};
	double *const p2[2] = {&ex[2 * (sm + sc + sq)], &ex[(2 * (sm + sc + sq)) + sp]};
	if (k->plane) plane_add(k, f, m2, c2, q2, p2);

	for (int i = 0; i < nu; i++) {
		for (int j = 0; j < nu; j++) {
			const size_t ij = ((size_t)i * nu) + j;
			a[ij] = d_mul(d_complex(k->mat[ij] + m2[0][ij], m2[1][ij]), gam[i / 2]);
		}
		a[((size_t)i * nu) + i] = d_add(a[((size_t)i * nu) + i], d_complex(1, 0));
	}
	lu_decomp(nu, a, piv);
	for (int i = 0; i < n; i++) {
		for (int u = 0; u < nu; u++) x[u] = d_mul(d_complex(k->co[((size_t)u * n) + i] + q2[0][((size_t)u * n) + i], q2[1][((size_t)u * n) + i]), gam[u / 2]);
		lu_solve(nu, a, piv, x);
		for (int c = 0; c < nc; c++) {
			pt[c] = d_complex(k->pot[(i * nc) + c] + p2[0][(i * nc) + c], p2[1][(i * nc) + c]);
			for (int u = 0; u < nu; u++) {
				const size_t cu = ((size_t)c * nu) + u;
				pt[c] = d_add(pt[c], d_mul(d_complex(k->cst[cu] + c2[0][cu], c2[1][cu]), x[u]));
			}
		}
		for (int j = 0; j < n; j++) {
			d_complex_t p = pt[j], z = d_complex(0, 0);
			if (nc > n) p = d_sub(p, pt[n]);
			for (int b = 0; b < k->nb; b++) {
				z = d_add(z, d_rmul((b < nc) ? (k->q[(i * nc) + b] * k->q[(j * nc) + b]) : 1, zi[b]));
			}
			zs[(i * n) + j] = d_add(z, d_complex(-wl * p.i, wl * p.r));
		}
	}
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < i; j++) {
			zs[(i * n) + j] = zs[(j * n) + i] = d_rmul(0.5, d_add(zs[(i * n) + j], zs[(j * n) + i]));
		}
	}
	free(ex);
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
	free(k);
}
