/*
mtl.c

多導体の伝送線路 (mtl) : n 本の信号導体 + 基準導体

  dV/dz = -Zs I,  dI/dz = -Yp V       (V は基準導体に対する電圧)
  Zs = R + Rs sqrt(f) (1 + j) + j w L
  Yp = G + w C tanδ + j w C           (どれも n x n の対称行列)

電信方程式の解は、1 本の線路 (mna.c の tline) と同じ進行波の形を行列にした

  V1 - Zc I1 = P (V2 + Zc I2),   V2 - Zc I2 = P (V1 + Zc I1)
  Γ = sqrt(Zs Yp),  Zc = Γ^-1 Zs,  P = exp(-Γ len)

になる (I1、I2 はどちらの端でも線路へ流れ込む向き)。cot / csc を含まないので、どの電気長でも
係数は有界。

モード分解 (Zs Yp の固有ベクトル) は使わない。均質な媒質では L C が単位行列の定数倍になって
固有値が全部重なり、固有ベクトルが決まらない (損失を少し入れると欠陥に近い行列にもなる) ので、
平方根と指数関数を行列のまま計算する :
  平方根 : Denman-Beavers 反復。無損失だと Zs Yp = -w^2 L C の固有値が主値の分岐 (負の実軸) に
           ちょうど乗る。固有値の偏角は [0, π] にあるので、M = -j Zs Yp に回して [-π/2, π/2] に
           し、Γ = e^{jπ/4} sqrt(M) とする (Re Γ >= 0 の減衰側)
  指数   : 2^-s 倍して Taylor 級数、s 回 2 乗
*/

#include "peec.h"

// c = a b (n x n)
static void mmul(int n, const d_complex_t *a, const d_complex_t *b, d_complex_t *c)
{
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			d_complex_t t = d_complex(0, 0);
			for (int k = 0; k < n; k++) t = d_add(t, d_mul(a[(i * n) + k], b[(k * n) + j]));
			c[(i * n) + j] = t;
		}
	}
}

// b = a^-1 (部分ピボットの Gauss-Jordan、w [n x n] は作業域)
static void minv(int n, const d_complex_t *a, d_complex_t *b, d_complex_t *w)
{
	for (int q = 0; q < n * n; q++) {
		w[q] = a[q];
		b[q] = d_complex(((q % (n + 1)) == 0) ? 1 : 0, 0);
	}
	for (int k = 0; k < n; k++) {
		int m = k;
		for (int i = k + 1; i < n; i++) {
			if (d_abs(w[(i * n) + k]) > d_abs(w[(m * n) + k])) m = i;
		}
		for (int j = 0; (m != k) && (j < n); j++) {
			d_complex_t t = w[(k * n) + j];
			w[(k * n) + j] = w[(m * n) + j];
			w[(m * n) + j] = t;
			t = b[(k * n) + j];
			b[(k * n) + j] = b[(m * n) + j];
			b[(m * n) + j] = t;
		}
		const d_complex_t pv = d_inv(w[(k * n) + k]);
		for (int j = 0; j < n; j++) {
			w[(k * n) + j] = d_mul(pv, w[(k * n) + j]);
			b[(k * n) + j] = d_mul(pv, b[(k * n) + j]);
		}
		for (int i = 0; i < n; i++) {
			if (i == k) continue;
			const d_complex_t f = w[(i * n) + k];
			for (int j = 0; j < n; j++) {
				w[(i * n) + j] = d_sub(w[(i * n) + j], d_mul(f, w[(k * n) + j]));
				b[(i * n) + j] = d_sub(b[(i * n) + j], d_mul(f, b[(k * n) + j]));
			}
		}
	}
}

// 行の絶対値の和の最大値
static double mnorm(int n, const d_complex_t *a)
{
	double m = 0;
	for (int i = 0; i < n; i++) {
		double t = 0;
		for (int j = 0; j < n; j++) t += d_abs(a[(i * n) + j]);
		if (t > m) m = t;
	}
	return m;
}

/*
誘電体の因果的な分散 (tline_diel / mtl_diel、広帯域 Debye = Djordjevic-Sarkar)

緩和周波数が f1 - f2 に対数で一様に分布した Debye 極の和は F(f) = ln((f2 + jf)/(f1 + jf)) に比例する。
f0 で与えた C と tanδ を再現するように

  C(f) = C (1 + tanδ h(f)),   h(f) = -(F(f) - Re F(f0))/Im F(f0)      (h(f0) = -j)

とする。一定の tanδ と一定の C の組は Kramers-Kronig の関係を満たさない (応答が先走る) が、これは満たす。
f1 - f2 の中では tanδ がほぼ一定、C は対数で減る。
*/
static d_complex_t ds_f(double f, const double *fd)
{
	return d_complex(0.5 * log(((fd[2] * fd[2]) + (f * f)) / ((fd[1] * fd[1]) + (f * f))), atan2(f, fd[2]) - atan2(f, fd[1]));
}

d_complex_t diel_shape(double f, const double *fd)
{
	const d_complex_t f0 = ds_f(fd[0], fd);
	return d_rmul(-1 / f0.i, d_sub(ds_f(f, fd), d_complex(f0.r, 0)));
}

// f -> ∞ の h (負の実数。C(∞) = C (1 + tanδ h∞) は正でなければならない)
double diel_hinf(const double *fd)
{
	const d_complex_t f0 = ds_f(fd[0], fd);
	return f0.r / f0.i;
}

// h(s) - h∞ = diel_weight ln((w2 + s)/(w1 + s)) の係数 (正)
double diel_weight(const double *fd)
{
	return -1 / ds_f(fd[0], fd).i;
}

// 特性インピーダンス行列 zc と透過行列 pp (どちらも [n x n]、行優先)
void mtl_wave(const mtl_t *e, double omega, d_complex_t *zc, d_complex_t *pp)
{
	const int n = e->n, nn = n * n;
	const double rf = sqrt(omega / (2 * PI));
	d_complex_t *wk = (d_complex_t *)calloc((size_t)8 * nn, sizeof(d_complex_t));
	d_complex_t *zs = wk, *yp = &wk[nn], *x = &wk[2 * nn], *y = &wk[3 * nn];
	d_complex_t *xi = &wk[4 * nn], *yi = &wk[5 * nn], *w = &wk[6 * nn], *g = &wk[7 * nn];

	for (int q = 0; q < nn; q++) {
		const double s = e->rs[q] * rf;
		zs[q] = d_rmul(e->len, d_complex(e->r[q] + s, s + (omega * e->l[q])));
		yp[q] = d_rmul(e->len, d_complex(e->g[q] + (e->usecd ? (omega * e->cd[q]) : (omega * e->c[q] * e->tand)), omega * e->c[q]));
	}

	if (e->fd[0] > 0) {
		// 分散 : G + jω (C + Cd h(f))、Cd = C tanδ (被覆があれば材料ごとの重み付き)
		const d_complex_t h = diel_shape(omega / (2 * PI), e->fd);
		for (int q = 0; q < nn; q++) {
			const double cd = e->usecd ? e->cd[q] : (e->c[q] * e->tand);
			yp[q] = d_rmul(e->len, d_complex(e->g[q] - (omega * cd * h.i), omega * (e->c[q] + (cd * h.r))));
		}
	}

	if (e->xk != NULL) {
		xs_zs(e->xk, omega / (2 * PI), zs);
		for (int q = 0; q < nn; q++) zs[q] = d_rmul(e->len, zs[q]);
	}

	// x = M / sc、y = 1 から x -> sqrt(M / sc)
	mmul(n, zs, yp, x);
	const double sc = mnorm(n, x);
	for (int q = 0; q < nn; q++) {
		x[q] = d_rmul(1 / sc, d_complex(x[q].i, -x[q].r));
		y[q] = d_complex(((q % (n + 1)) == 0) ? 1 : 0, 0);
	}
	double last = 1e300;
	for (int it = 0; it < 60; it++) {
		minv(n, x, xi, w);
		minv(n, y, yi, w);
		for (int q = 0; q < nn; q++) {
			const d_complex_t xn = d_rmul(0.5, d_add(x[q], yi[q]));
			w[q] = d_sub(xn, x[q]);
			x[q] = xn;
			y[q] = d_rmul(0.5, d_add(y[q], xi[q]));
		}
		// 2 次収束。丸めの水準に達して変化が減らなくなったら終わる
		const double d = mnorm(n, w) / mnorm(n, x);
		if ((d < 1e-15) || ((d < 1e-9) && (d >= last))) break;
		last = d;
	}

	// g = Γ len = e^{jπ/4} sqrt(sc) x
	const double h = sqrt(0.5 * sc);
	for (int q = 0; q < nn; q++) g[q] = d_mul(d_complex(h, h), x[q]);
	minv(n, g, xi, w);
	mmul(n, xi, zs, zc);

	// pp = exp(-g)
	int s = 0;
	double t = mnorm(n, g);
	while (t > 0.5) {
		t *= 0.5;
		s++;
	}
	const double fs = -ldexp(1, -s);
	for (int q = 0; q < nn; q++) {
		g[q] = d_rmul(fs, g[q]);
		y[q] = pp[q] = d_complex(((q % (n + 1)) == 0) ? 1 : 0, 0);
	}
	for (int k = 1; k <= 16; k++) {
		mmul(n, y, g, w);
		for (int q = 0; q < nn; q++) {
			y[q] = d_rmul(1.0 / k, w[q]);
			pp[q] = d_add(pp[q], y[q]);
		}
	}
	for (int k = 0; k < s; k++) {
		mmul(n, pp, pp, w);
		memcpy(pp, w, (size_t)nn * sizeof(d_complex_t));
	}
	free(wk);
}

// 対称行列が (半) 正定値か。strict = 1 なら正定値
static int isposdef(int n, const double *a, int strict)
{
	double *l = (double *)calloc((size_t)n * n, sizeof(double));
	int ok = 1;
	for (int i = 0; ok && (i < n); i++) {
		for (int j = 0; j <= i; j++) {
			double t = a[(i * n) + j];
			for (int k = 0; k < j; k++) t -= l[(i * n) + k] * l[(j * n) + k];
			const double eps = 1e-12 * sqrt(fabs(a[(i * n) + i] * a[(j * n) + j]));
			if (i == j) {
				if (strict ? (t <= eps) : (t < -eps)) ok = 0;
				l[(i * n) + i] = (t > eps) ? sqrt(t) : 0;
			}
			else if (l[(j * n) + j] > 0) l[(i * n) + j] = t / l[(j * n) + j];
			else if (fabs(t) > eps) ok = 0;
		}
	}
	free(l);
	return ok;
}

// 入力の検査 (断面の寸法で書いたときは先に行列を作る)。問題があれば理由を返す (無ければ NULL)
const char *mtl_check(mtl_t *e)
{
	const int n = e->n;
	if (e->bar) {
		if (e->nwx > 0) return "mtl_bar cannot be combined with mtl_wire";
		if (e->ncoat > 0) return "mtl_bar cannot be combined with mtl_coat";
		if ((e->ref != 1) && (e->ref != 4)) return "mtl_bar needs mtl_ref = plane or bar";
		e->nwx = n;
	}
	else if (e->ref == 4) return "mtl_ref = bar needs mtl_bar";
	if ((e->nsub > 0) && (!e->bar || (e->ref != 1))) return "mtl_sub needs mtl_bar and mtl_ref = plane";
	e->usecd = (e->ncoat > 0) || (e->nsub > 0);
	if ((e->nwx > 0) || (e->ref > 0)) {
		if (e->nwx == 0) return "mtl_ref needs mtl_wire";
		if (e->ref == 0) return "mtl_wire needs mtl_ref";
		if (e->setl || e->setc) return "mtl_wire cannot be combined with mtl_l / mtl_c";
		if (e->setr && (e->sig > 0)) return "mtl_sigma cannot be combined with mtl_r / mtl_rs";
		const char *msg = e->bar ? xs_bars(e) : xs_matrices(e);
		if ((msg == NULL) && e->bar && e->skin) msg = xs_barskin(e);
		if (msg != NULL) return msg;
		e->setl = e->setc = 1;
	}
	else if ((e->er != 1) || (e->sig > 0) || (e->ncoat > 0) || e->skin) return "mtl_er / mtl_sigma / mtl_coat / mtl_skin need mtl_wire";
	if ((e->ncoat == 0) && (e->tandc != e->tand)) return "mtl_tand : the second value (coating) needs mtl_coat";
	if ((e->ncoat > 0) && (e->ntandl > e->nlay)) return "mtl_tand : more values than layers of mtl_coat";
	for (int i = 0; i < e->nsub; i++) {
		if (e->sub[i][2] > e->tandc) e->tandc = e->sub[i][2];
	}
	if (!e->setl) return "mtl_l is missing";
	if (!e->setc) return "mtl_c is missing";
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < i; j++) {
			if (e->c[(i * n) + j] > 0) return "off-diagonal elements of mtl_c must be <= 0 (Maxwell capacitance matrix)";
			if (e->g[(i * n) + j] > 0) return "off-diagonal elements of mtl_g must be <= 0";
		}
	}
	if (!isposdef(n, e->l, 1)) return "mtl_l is not positive definite";
	if (!isposdef(n, e->c, 1)) return "mtl_c is not positive definite";
	if (e->fd[0] > 0) {
		if (!(e->tand + e->tandc > 0)) return "mtl_diel needs mtl_tand";
		double ci[MTL_MAXN * MTL_MAXN];
		const double h = diel_hinf(e->fd);
		for (int q = 0; q < n * n; q++) ci[q] = e->c[q] + (h * (e->usecd ? e->cd[q] : (e->c[q] * e->tand)));
		if (!isposdef(n, ci, 1)) return "mtl_diel : tanδ is too large for the band (C is not positive at high frequencies)";
	}
	if (!isposdef(n, e->r, 0)) return "mtl_r is not positive semidefinite";
	if (!isposdef(n, e->rs, 0)) return "mtl_rs is not positive semidefinite";
	if (!isposdef(n, e->g, 0)) return "mtl_g is not positive semidefinite";
	return NULL;
}

/*
無損失の線路のモード分解 (SPICE への書き出し用)

C = K K^T (Cholesky)、K^T L K = Q diag(λ) Q^T (実対称なので Jacobi 法で必ず対角化でき、均質な媒質で
λ が全部重なっても Q は直交行列) として

  V = Tv Vm,  Im = Tv^T I,   Tv = K^-T Q D        (D は各列の最大の要素を 1 にする倍率 d_k)
  モード k は遅延 len sqrt(λ_k)、特性インピーダンス sqrt(λ_k)/d_k^2 の独立した線路

tv [n x n] (行 = 導体、列 = モード)、zm [n]、td [n]。
*/
void mtl_modes(const mtl_t *e, double *tv, double *zm, double *td)
{
	const int n = e->n;
	double k[MTL_MAXN][MTL_MAXN] = {{0}}, a[MTL_MAXN][MTL_MAXN], q[MTL_MAXN][MTL_MAXN];
	for (int i = 0; i < n; i++) {
		for (int j = 0; j <= i; j++) {
			double t = e->c[(i * n) + j];
			for (int m = 0; m < j; m++) t -= k[i][m] * k[j][m];
			k[i][j] = (i == j) ? sqrt(t) : (t / k[j][j]);
		}
	}
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			double t = 0;
			for (int r = 0; r < n; r++) {
				for (int s = 0; s < n; s++) t += k[r][i] * e->l[(r * n) + s] * k[s][j];
			}
			a[i][j] = t;
			q[i][j] = (i == j) ? 1 : 0;
		}
	}
	for (int sweep = 0; sweep < 60; sweep++) {
		double off = 0, dia = 0;
		for (int i = 0; i < n; i++) {
			dia += a[i][i] * a[i][i];
			for (int j = 0; j < i; j++) off += a[i][j] * a[i][j];
		}
		if (off <= 1e-32 * dia) break;
		for (int i = 0; i < n - 1; i++) {
			for (int j = i + 1; j < n; j++) {
				if (a[i][j] == 0) continue;
				const double th = (a[j][j] - a[i][i]) / (2 * a[i][j]);
				const double t = ((th >= 0) ? 1 : -1) / (fabs(th) + sqrt((th * th) + 1));
				const double c = 1 / sqrt((t * t) + 1), s = t * c;
				for (int m = 0; m < n; m++) {
					const double x = a[m][i], y = a[m][j];
					a[m][i] = (c * x) - (s * y);
					a[m][j] = (s * x) + (c * y);
				}
				for (int m = 0; m < n; m++) {
					const double x = a[i][m], y = a[j][m];
					a[i][m] = (c * x) - (s * y);
					a[j][m] = (s * x) + (c * y);
				}
				for (int m = 0; m < n; m++) {
					const double x = q[m][i], y = q[m][j];
					q[m][i] = (c * x) - (s * y);
					q[m][j] = (s * x) + (c * y);
				}
			}
		}
	}
	for (int m = 0; m < n; m++) {
		// K^T x = q_m (後退代入)
		double mx = 0;
		for (int i = n - 1; i >= 0; i--) {
			double t = q[i][m];
			for (int r = i + 1; r < n; r++) t -= k[r][i] * tv[(r * n) + m];
			tv[(i * n) + m] = t / k[i][i];
			if (fabs(tv[(i * n) + m]) > fabs(mx)) mx = tv[(i * n) + m];
		}
		for (int i = 0; i < n; i++) tv[(i * n) + m] /= mx;
		zm[m] = sqrt(a[m][m]) * mx * mx;
		td[m] = e->len * sqrt(a[m][m]);
	}
}

void mtl_free(mtl_t *e)
{
	xs_free(e->xk);
	free(e->node);
	free(e->l);
}
