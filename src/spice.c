/*
spice.c — 準静的な PEEC 等価回路の SPICE ネットリスト出力 (spice = 1 → peec.cir)

部分要素等価回路をそのまま回路素子に書き出す (Ruehli の PEEC の古典的な使い方)。

  導体セル k (n1 -> n2)      : R_k (DC 抵抗) と部分インダクタンス Lp_kk の直列
                               n1 —R— X_k —L— n2 (内部節点 X_k、R = 0 なら L だけ)
  誘電体セル                 : 過剰容量 C_e = eps0 (epsr - 1) A/len と Lp の直列 (分散は R / L / C の枝、sp_excess)
  相互部分インダクタンス     : K_kl = Lp_kl / sqrt(Lp_kk Lp_ll)  (|K| <= kmin は省く)
  容量性 PEEC (C = P^-1)     : Maxwell の容量行列を枝に分ける
                               節点 - 基準 : Σ_j C_ij、節点 i - j : -C_ij
  集中定数・電源・線路       : そのまま (R / C / L / K / V / I / T)
  損失のある線路 (分割数を書いたとき) : 無損失の線路と集中した損失の縦続 (下の sp_lossy)
  多導体の線路 (mtl、無損失) : モードごとの理想線路 T と、端子との間の従属電源 (mtl.c の mtl_modes)
                               端子 i : 0 V の電流計 VM と、V_i = Σ_k Tv_ik Vm_k を作る E の直列
                               モード k : Im_k = Σ_i Tv_ik I_i を注入する F と、対地の線路 T

基準節点 0 は容量性 PEEC なら無限遠 (地板があれば地板)。L の向きは区間の向き
(n1 側に dot) で、Lp の符号 (逆向きの区間で負) は K の符号に入る。部分要素は
準静的 (f = 0) の値で、遅延・表皮効果の周波数依存は表せない (ログとファイルに
注記)。誤差の無い書き出しなので、ネットリストを OpenPEEC の集中定数に読み戻すと
元の PEEC と同じ Zin になる (peec_check.sh が判定する)。
数値は %.16e (17 桁) で書き、double の往復で値が変わらないようにする。
*/

#include "peec.h"

// SPICE の節点名 : 0 はそのまま、それ以外は N<id>
static void nodename(int id, char *buf, size_t n)
{
	if (id == 0) snprintf(buf, n, "0");
	else snprintf(buf, n, "N%d", id);
}

/*
損失のある線路 (spice = 1 kmin 分割数)

長さ len を N 区間に分け、無損失の線路と集中した損失を対称に並べる (誤差は区間長の 2 乗) :

  [Y/2] 線路h/2 [Z] 線路h/2 [Y] 線路h/2 [Z] 線路h/2 [Y] ... [Y/2]      (h = len/N)

  Z(s) = h (R + Rs sqrt(s/π))      ((1 + j) sqrt(f) = sqrt(s/π))
  Y(s) = h (G + s Cd (h(s) - h∞))  (tline_diel / mtl_diel。線路の側の C は f -> ∞ の値 C + Cd h∞)

スカラーの関数は、正の素子だけの和で書ける (対数間隔 dt の台形則。s = jω では dt に対して指数的に正確) :

  sqrt(s) = 1/π ∫ s/(s + x) sqrt(x) dt,  x = e^t           -> R と L の並列の直列 (両端の外側は等比級数の和で R と L 1 個ずつ)
  ln((w2 + s)/(w1 + s)) = ∫ x/(x + s) dt  (w1 < x < w2)    -> R と C の直列の並列

厳密な内部インピーダンスを持つ線路 (mtl_skin = 1、tline ... coax) は Zi(f) = Zs(f) - jωL (L = 外部インダクタンス) を

  Zi_ij(s) = a0 + a1 s + Σ_k b_k s/(s + x_k)        (x_k は対数間隔に固定、係数は行列の要素ごとの最小二乗)

に当てはめて書く。掃引の下端の 1/100 から上端の 10 倍までを合わせる。

行列 (導体間の結合) は、電流 I_j の写しを流したスカラーの 1 端子対の電圧を、E で R_ij / Rs_ij 倍して足す。
*/
#define SP_PER_DECADE 2         // 分枝の数 (10 倍あたり)
#define SP_MAXFIT 40            // 内部インピーダンスの当てはめの項の数の上限

typedef struct {
	FILE *fp;
	int  id;                      // 素子・節点の番号
	double w1, w2;                // 表皮効果の分枝の範囲 [rad/s]
	int    nfit;                  // 内部インピーダンスの当てはめの項の数 (0 = 使わない)
	double xf[SP_MAXFIT];         // 極 x_k (0 番と 1 番は a0 と a1)
	double fit[MTL_MAXN * MTL_MAXN * SP_MAXFIT];
} splossy_t;

// 基底 q の値 (s = jw)
static d_complex_t fit_base(const splossy_t *o, int q, double w)
{
	if (q == 0) return d_complex(1, 0);
	if (q == 1) return d_complex(0, w / o->w2);
	const double x = o->xf[q], d = (w * w) + (x * x);
	return d_complex(w * w / d, w * x / d);
}

// 当てはめに使う周波数 fa (fb/fa)^(k/(nf-1)) の範囲と数 nf。戻り値 = 枝の数
static int sp_band(const peec_t *p, int bar, double *fa, double *fb, int *nf)
{
	*fa = 0.01 * freq_at(p, 0);
	*fb = 10 * freq_at(p, p->nfreq - 1);
	int nq = 2 + (int)ceil(SP_PER_DECADE * log10(*fb / *fa)) + 1;
	if (nq > SP_MAXFIT) nq = SP_MAXFIT;
	*nf = (bar ? 2 : 4) * nq;
	return nq;
}

// 内部インピーダンス Zi(f) = Zs - jωL を当てはめる。t != NULL なら同軸 (n = 1)
static void sp_fit(splossy_t *o, const peec_t *p, const mtl_t *e, const tline_t *t)
{
	const int n = e->n, nn = n * n;
	double fa, fb;
	int nf;
	const int nq = sp_band(p, (e != NULL) && e->bar, &fa, &fb, &nf), nr = (2 * nf) + nq;     // 実部・虚部 + 正則化の行
	d_complex_t *z = (d_complex_t *)malloc((size_t)nf * nn * sizeof(d_complex_t));
	double *a = (double *)malloc((size_t)nr * nq * sizeof(double));
	double *b = (double *)malloc((size_t)nr * sizeof(double));
	double *r = (double *)malloc((size_t)nq * nq * sizeof(double));
	o->nfit = nq;
	o->xf[0] = o->xf[1] = 0;
	for (int q = 2; q < nq; q++) o->xf[q] = 2 * PI * fa * pow(fb / fa, (double)(q - 2) / (nq - 3));
	for (int k = 0; k < nf; k++) {
		const double f = fa * pow(fb / fa, (double)k / (nf - 1));
		if (t != NULL) z[k] = d_add(zint_core(t->ra, t->sigma, f), zint_tube(t->rb, t->rc, t->sigs, f));
		else {
			xs_zs(e->xk, f, &z[(size_t)k * nn]);
			for (int m = 0; m < nn; m++) z[((size_t)k * nn) + m].i -= 2 * PI * f * e->l[m];
		}
	}
	for (int m = 0; m < nn; m++) {
		const int d1 = (m / n) * (n + 1), d2 = (m % n) * (n + 1);
		// 重み = 1/sqrt(|Zii Zjj|)
		for (int k = 0; k < nf; k++) {
			const d_complex_t *zk = &z[(size_t)k * nn];
			const double wt = 1 / sqrt(d_abs(zk[d1]) * d_abs(zk[d2]));
			for (int q = 0; q < nq; q++) {
				const d_complex_t v = d_rmul(wt, fit_base(o, q, 2 * PI * fa * pow(fb / fa, (double)k / (nf - 1))));
				a[(2 * k * nq) + q] = v.r;
				a[(((2 * k) + 1) * nq) + q] = v.i;
			}
			b[2 * k] = wt * zk[m].r;
			b[(2 * k) + 1] = wt * zk[m].i;
		}
		// 列を規格化し、修正 Gram-Schmidt (2 回) で QR にする
		double sc[SP_MAXFIT];
		for (int q = 0; q < nq; q++) {
			double t2 = 0;
			for (int i = 0; i < 2 * nf; i++) t2 += a[(i * nq) + q] * a[(i * nq) + q];
			sc[q] = 1 / sqrt(t2);
			for (int i = 0; i < 2 * nf; i++) a[(i * nq) + q] *= sc[q];
			for (int i = 0; i < nq; i++) a[(((2 * nf) + i) * nq) + q] = (i == q) ? 1e-8 : 0;
			b[(2 * nf) + q] = 0;
		}
		memset(r, 0, (size_t)nq * nq * sizeof(double));
		double *c = &o->fit[m * SP_MAXFIT];
		for (int q = 0; q < nq; q++) {
			for (int pass = 0; pass < 2; pass++) {
				for (int j = 0; j < q; j++) {
					double t2 = 0;
					for (int i = 0; i < nr; i++) t2 += a[(i * nq) + j] * a[(i * nq) + q];
					r[(j * nq) + q] += t2;
					for (int i = 0; i < nr; i++) a[(i * nq) + q] -= t2 * a[(i * nq) + j];
				}
			}
			double t2 = 0;
			for (int i = 0; i < nr; i++) t2 += a[(i * nq) + q] * a[(i * nq) + q];
			t2 = sqrt(t2);
			r[(q * nq) + q] = t2;
			c[q] = 0;
			for (int i = 0; i < nr; i++) {
				a[(i * nq) + q] /= t2;
				c[q] += a[(i * nq) + q] * b[i];
			}
			for (int i = 0; i < nr; i++) b[i] -= c[q] * a[(i * nq) + q];
		}
		for (int q = nq - 1; q >= 0; q--) {
			for (int j = q + 1; j < nq; j++) c[q] -= r[(q * nq) + j] * c[j];
			c[q] /= r[(q * nq) + q];
		}
		for (int q = 0; q < nq; q++) c[q] *= sc[q];
	}
	free(z);
	free(a);
	free(b);
	free(r);
}

// 当てはめた内部インピーダンスの直列 (h 倍)
static void sp_series_fit(splossy_t *o, int n, double h, char na[][32], char nb[][32])
{
	const int u = ++o->id;
	for (int j = 0; j < n; j++) {
		for (int q = 0; q < o->nfit; q++) {
			// ZH の電圧 = 基底 q × I_j
			fprintf(o->fp, "FH%d_%d_%d 0 ZH%d_%d_%d VL%d_%d 1\n", u, j + 1, q, u, j + 1, q, u, j + 1);
			if (q != 1) fprintf(o->fp, "RH%d_%d_%d ZH%d_%d_%d 0 1\n", u, j + 1, q, u, j + 1, q);
			if (q != 0) fprintf(o->fp, "LH%d_%d_%d ZH%d_%d_%d 0 %.16e\n", u, j + 1, q, u, j + 1, q, 1 / ((q == 1) ? o->w2 : o->xf[q]));
		}
	}
	for (int i = 0; i < n; i++) {
		int m = 0;
		fprintf(o->fp, "VL%d_%d %s ZL%d_%d_0 0\n", u, i + 1, na[i], u, i + 1);
		for (int j = 0; j < n; j++) {
			for (int q = 0; q < o->nfit; q++) {
				fprintf(o->fp, "EL%d_%d_%d ZL%d_%d_%d ZL%d_%d_%d ZH%d_%d_%d 0 %.16e\n", u, i + 1, m + 1, u, i + 1, m, u, i + 1, m + 1,
					u, j + 1, q, h * o->fit[(((i * n) + j) * SP_MAXFIT) + q]);
				m++;
			}
		}
		fprintf(o->fp, "VK%d_%d ZL%d_%d_%d %s 0\n", u, i + 1, u, i + 1, m, nb[i]);
	}
}

static int lossy(const mtl_t *e)
{
	int k = e->skin || (e->tand + e->tandc > 0);
	for (int q = 0; q < e->n * e->n; q++) {
		if ((e->r[q] != 0) || (e->rs[q] != 0) || (e->g[q] != 0)) k = 1;
	}
	return k;
}

// 無損失の線路 (長さは e->len)。na / nb = 両端の導体の節点名、ra / rb = 基準
static void sp_ideal(splossy_t *o, const mtl_t *e, char na[][32], const char *ra, char nb[][32], const char *rb)
{
	const int n = e->n, u = ++o->id;
	double tv[MTL_MAXN * MTL_MAXN], zm[MTL_MAXN], td[MTL_MAXN];
	mtl_modes(e, tv, zm, td);
	for (int k = 0; k < n; k++) {
		fprintf(o->fp, "TZ%d_%d ZM%d_%d_1 0 ZM%d_%d_2 0 Z0=%.16e TD=%.16e\n", u, k + 1, u, k + 1, u, k + 1, zm[k], td[k]);
	}
	for (int s = 0; s < 2; s++) {
		for (int i = 0; i < n; i++) {
			fprintf(o->fp, "VZ%d_%d_%d %s ZY%d_%d_%d_1 0\n", u, i + 1, s + 1, s ? nb[i] : na[i], u, i + 1, s + 1);
			for (int k = 0; k < n; k++) {
				fprintf(o->fp, "EZ%d_%d_%d_%d ZY%d_%d_%d_%d ", u, i + 1, k + 1, s + 1, u, i + 1, s + 1, k + 1);
				if (k < n - 1) fprintf(o->fp, "ZY%d_%d_%d_%d", u, i + 1, s + 1, k + 2);
				else fprintf(o->fp, "%s", s ? rb : ra);
				fprintf(o->fp, " ZM%d_%d_%d 0 %.16e\n", u, k + 1, s + 1, tv[(i * n) + k]);
				fprintf(o->fp, "FZ%d_%d_%d_%d 0 ZM%d_%d_%d VZ%d_%d_%d %.16e\n", u, i + 1, k + 1, s + 1,
					u, k + 1, s + 1, u, i + 1, s + 1, tv[(i * n) + k]);
			}
		}
	}
}

// 直列の損失 h (R + Rs sqrt(s/π))
static void sp_series(splossy_t *o, const mtl_t *e, double h, char na[][32], char nb[][32])
{
	const int n = e->n, u = ++o->id;
	const double dt = log(10.0) / SP_PER_DECADE;
	const int nx = (int)ceil(log(o->w2 / o->w1) / dt);
	for (int j = 0; j < n; j++) {
		// ZA の電圧 = I_j、ZB の電圧 = sqrt(s/π) I_j
		double r = 0, rs = 0;
		for (int i = 0; i < n; i++) {
			r += fabs(e->r[(i * n) + j]);
			rs += fabs(e->rs[(i * n) + j]);
		}
		if (r > 0) {
			fprintf(o->fp, "FA%d_%d 0 ZA%d_%d VL%d_%d 1\n", u, j + 1, u, j + 1, u, j + 1);
			fprintf(o->fp, "RA%d_%d ZA%d_%d 0 1\n", u, j + 1, u, j + 1);
		}
		if (rs > 0) {
			const double c = dt / (PI * sqrt(PI)), g = 1 / (exp(0.5 * dt) - 1);
			const double t0 = log(o->w1);
			fprintf(o->fp, "FB%d_%d 0 ZB%d_%d_0 VL%d_%d 1\n", u, j + 1, u, j + 1, u, j + 1);
			for (int k = 0; k <= nx; k++) {
				const double x = exp(t0 + (k * dt)), rk = c * sqrt(x);
				fprintf(o->fp, "RB%d_%d_%d ZB%d_%d_%d ZB%d_%d_%d %.16e\n", u, j + 1, k + 1, u, j + 1, k, u, j + 1, k + 1, rk);
				fprintf(o->fp, "LB%d_%d_%d ZB%d_%d_%d ZB%d_%d_%d %.16e\n", u, j + 1, k + 1, u, j + 1, k, u, j + 1, k + 1, rk / x);
			}
			fprintf(o->fp, "RB%d_%d_0 ZB%d_%d_%d ZB%d_%d_T %.16e\n", u, j + 1, u, j + 1, nx + 1, u, j + 1, c * g * sqrt(o->w1));
			fprintf(o->fp, "LB%d_%d_0 ZB%d_%d_T 0 %.16e\n", u, j + 1, u, j + 1, c * g / exp(0.5 * (t0 + (nx * dt))));
		}
	}
	for (int i = 0; i < n; i++) {
		fprintf(o->fp, "VL%d_%d %s ZL%d_%d_0 0\n", u, i + 1, na[i], u, i + 1);
		int m = 0;
		for (int j = 0; j < n; j++) {
			for (int s = 0; s < 2; s++) {
				const double v = h * (s ? e->rs[(i * n) + j] : e->r[(i * n) + j]);
				if (v == 0) continue;
				fprintf(o->fp, "EL%d_%d_%d ZL%d_%d_%d ZL%d_%d_%d Z%c%d_%d%s 0 %.16e\n", u, i + 1, m + 1, u, i + 1, m, u, i + 1, m + 1,
					s ? 'B' : 'A', u, j + 1, s ? "_0" : "", v);
				m++;
			}
		}
		fprintf(o->fp, "VK%d_%d ZL%d_%d_%d %s 0\n", u, i + 1, u, i + 1, m, nb[i]);
	}
}

// 並列の損失 h (G + s Cd (h(s) - h∞))
static void sp_shunt(splossy_t *o, const mtl_t *e, double h, char na[][32], const char *ref)
{
	const int n = e->n, u = ++o->id;
	int nx = 0;
	double dt = 0;
	if (e->fd[0] > 0) {
		const double lr = log(e->fd[2] / e->fd[1]);
		nx = (int)ceil(lr / (log(10.0) / SP_PER_DECADE));
		dt = lr / nx;
	}
	const double sc = (nx > 0) ? diel_weight(e->fd) : 0;
	for (int i = 0; i < n; i++) {
		// 導体 i - 基準は行の和、導体 i - j は -M_ij
		for (int j = i; j < n; j++) {
			double g = 0, c = 0;
			for (int k = 0; k < n; k++) {
				if ((i != j) && (k != j)) continue;
				const int q = (i * n) + k;
				const double s = (i == j) ? 1 : -1;
				g += s * e->g[q];
				c += s * (e->usecd ? e->cd[q] : (e->c[q] * e->tand));
			}
			const char *b = (i == j) ? ref : na[j];
			if (g != 0) fprintf(o->fp, "RG%d_%d_%d %s %s %.16e\n", u, i + 1, j + 1, na[i], b, 1 / (h * g));
			for (int k = 0; (c != 0) && (k < nx); k++) {
				const double x = 2 * PI * e->fd[1] * exp((k + 0.5) * dt), ck = h * c * sc * dt;
				fprintf(o->fp, "RD%d_%d_%d_%d %s ZD%d_%d_%d_%d %.16e\n", u, i + 1, j + 1, k + 1, na[i], u, i + 1, j + 1, k + 1, 1 / (ck * x));
				fprintf(o->fp, "CD%d_%d_%d_%d ZD%d_%d_%d_%d %s %.16e\n", u, i + 1, j + 1, k + 1, u, i + 1, j + 1, k + 1, b, ck);
			}
		}
	}
}

static void sp_lossy(splossy_t *o, const mtl_t *e, int ns)
{
	const int n = e->n;
	const double h = e->len / ns;
	double cinf[MTL_MAXN * MTL_MAXN];
	mtl_t t = *e;
	t.len = 0.5 * h;
	t.c = cinf;
	for (int q = 0; q < n * n; q++) {
		cinf[q] = e->c[q] + ((e->fd[0] > 0) ? (diel_hinf(e->fd) * (e->usecd ? e->cd[q] : (e->c[q] * e->tand))) : 0);
	}
	// 節点 : a = 区間の左、b1 / b2 = Z の両側、c = 区間の右
	char a[MTL_MAXN][32], b1[MTL_MAXN][32], b2[MTL_MAXN][32], c[MTL_MAXN][32], ra[32], rc[32];
	nodename(e->node[2 * n], ra, sizeof(ra));
	for (int i = 0; i < n; i++) nodename(e->node[2 * i], a[i], sizeof(a[i]));
	sp_shunt(o, e, 0.5 * h, a, ra);
	for (int k = 0; k < ns; k++) {
		const int last = (k == ns - 1);
		const int u = ++o->id;
		if (last) nodename(e->node[(2 * n) + 1], rc, sizeof(rc));
		else snprintf(rc, sizeof(rc), "0");
		for (int i = 0; i < n; i++) {
			snprintf(b1[i], sizeof(b1[i]), "ZP%d_%d", u, i + 1);
			snprintf(b2[i], sizeof(b2[i]), "ZQ%d_%d", u, i + 1);
			if (last) nodename(e->node[(2 * i) + 1], c[i], sizeof(c[i]));
			else snprintf(c[i], sizeof(c[i]), "ZC%d_%d", u, i + 1);
		}
		sp_ideal(o, &t, a, ra, b1, "0");
		if (o->nfit > 0) sp_series_fit(o, n, h, b1, b2);
		else sp_series(o, e, h, b1, b2);
		sp_ideal(o, &t, b2, "0", c, rc);
		sp_shunt(o, e, last ? (0.5 * h) : h, c, rc);
		memcpy(a, c, sizeof(a));
		snprintf(ra, sizeof(ra), "%s", rc);
	}
}

// spice = 1 で書けない線路があれば理由を返す
const char *spice_lines(const peec_t *p)
{
	for (int i = 0; i < p->ntl; i++) {
		const tline_t *t = &p->tl[i];
		if (p->spsect == 0) {
			if (t->rlgc || (t->att != 1)) return "lossless tline (Z0 / delay)";
		}
		else {
			if ((t->rlgc == 1) && (t->rs > 0) && !t->rsx) return "the internal inductance (the last word of tline rlgc = 1) with skin effect";
			if (t->rlgc && (t->tand > 0) && !(t->fd[0] > 0)) return "tline_diel with tan(delta)";
		}
	}
	for (int i = 0; i < p->nml; i++) {
		const mtl_t *e = &p->ml[i];
		if (p->spsect == 0) {
			if (lossy(e)) return "lossless mtl (no mtl_r / mtl_rs / mtl_g / mtl_tand / mtl_sigma) or the number of line sections (spice = 1 kmin sections)";
		}
		else {
			if ((e->tand + e->tandc > 0) && !(e->fd[0] > 0)) return "mtl_diel with mtl_tand";
		}
	}
	return NULL;
}

/*
分散のある誘電体セルの過剰容量 jω c0 (ε* - 1) (c0 = eps0 A/len) を a - X_k 間の並列の枝で書く (近似なし) :

  eps_inf - 1                 : C
  Debye   de/(1 + jf/fp)      : R - C          C = c0 de、R = 1/(2π fp C)
  Lorentz (f0, de, g)         : R - L - C      C = c0 de、L = 1/(ω0^2 C)、R = g/(2π f0^2 C)
  Drude   (fp, g)             : R - L          L = 1/(ωp^2 c0)、R = 2π g L
  導電率 σ                     : R = eps0/(σ c0)

戻り値は最後に使った内部節点の番号。
*/
static int sp_excess(FILE *fp, const diel_t *dl, double c0, int k, const char *a, int nx)
{
	if (dl->epsinf != 1) fprintf(fp, "CE%d %s X%d %.16e\n", k, a, k, c0 * (dl->epsinf - 1));
	for (int i = 0; i < dl->npole; i++) {
		const int q = i + 1;
		const double w = 2 * PI * dl->pf[i], g = 2 * PI * dl->pg[i], c = c0 * dl->pde[i];
		if (dl->pkind[i] == POLE_SIGMA) {
			fprintf(fp, "RE%d_%d %s X%d %.16e\n", k, q, a, k, EPS0 / c);
			continue;
		}
		const int debye = (dl->pkind[i] != POLE_LORENTZ) && (dl->pkind[i] != POLE_DRUDE);
		const int drude = (dl->pkind[i] == POLE_DRUDE);
		const double l = debye ? 0 : (1 / (w * w * (drude ? c0 : c)));
		const double r = debye ? (1 / (w * c)) : (g * l);
		char na[32];
		snprintf(na, sizeof(na), "%s", a);
		if (r > 0) {
			fprintf(fp, "RE%d_%d %s X%d %.16e\n", k, q, na, ++nx, r);
			snprintf(na, sizeof(na), "X%d", nx);
		}
		if (drude) fprintf(fp, "LE%d_%d %s X%d %.16e\n", k, q, na, k, l);
		else {
			if (!debye) {
				fprintf(fp, "LE%d_%d %s X%d %.16e\n", k, q, na, ++nx, l);
				snprintf(na, sizeof(na), "X%d", nx);
			}
			fprintf(fp, "CE%d_%d %s X%d %.16e\n", k, q, na, k, c);
		}
	}
	return nx;
}

// 書き出す結合係数の行列 (|k| <= kmin は 0) が正定値か (Cholesky 分解。負の固有値があると SPICE の過渡解析が発散する)
static int k_posdef(const peec_t *p)
{
	const int n = p->nseg;
	double *a = (double *)malloc((size_t)n * n * sizeof(double));
	int ok = (a != NULL);
	for (int i = 0; ok && (i < n); i++) {
		double *ai = &a[(size_t)i * n];
		for (int j = 0; ok && (j <= i); j++) {
			const double *aj = &a[(size_t)j * n];
			double v = p->lp[((size_t)j * n) + i].r / sqrt(p->lp[((size_t)i * n) + i].r * p->lp[((size_t)j * n) + j].r);
			if ((i != j) && (fabs(v) <= p->spkmin)) v = 0;
			for (int k = 0; k < j; k++) v -= ai[k] * aj[k];
			if (i != j) ai[j] = v / aj[j];
			else if (v > 0) ai[i] = sqrt(v);
			else ok = 0;
		}
	}
	free(a);
	return ok;
}

int output_spice(const peec_t *p, const char *fn, FILE *fp_log)
{
	if (!p->spice) return 0;

	// 厳密な内部インピーダンスの当てはめ (sp_fit) に使う周波数を全部調べる (セルの数は周波数に単調でない)
	for (int i = 0; i < p->nml; i++) {
		double fa, fb;
		int nf;
		sp_band(p, 1, &fa, &fb, &nf);
		for (int k = 0; p->ml[i].bar && (k < nf); k++) {
			if (xs_toobig(&p->ml[i], fa * pow(fb / fa, (double)k / (nf - 1)))) return 1;
		}
	}

	FILE *fp = fopen(fn, "w");
	if (fp == NULL) {
		printf("*** %s open error\n", fn);
		return 1;
	}

	const int ns = p->nseg;
	const int nc = (p->capacitance && (p->cmat != NULL)) ? p->ncell : 0;
	char a[32], b[32], c[32], d[32];

	fprintf(fp, "* OpenPEEC quasi-static PEEC equivalent circuit\n");
	fprintf(fp, "* title : %s\n", p->title);
	fprintf(fp, "* reference node 0 = %s\n",
		p->gp ? "ground plane (image method)" : (nc > 0 ? "infinity (capacitive PEEC)" : "circuit ground"));
	fprintf(fp, "* partial elements at f = 0 : R = DC resistance, L = partial inductance Lp, K = Lp_kl/sqrt(Lp_kk Lp_ll)\n");
	if (p->retardation) {
		fprintf(fp, "* note : retardation = 1 in the input; the netlist holds the quasi-static (f = 0) elements\n");
	}
	if (p->skin) {
		fprintf(fp, "* note : skineffect = 1 in the input; the netlist holds the DC resistance only\n");
	}
	for (int i = 0; i < p->nport; i++) {
		nodename(p->port[i].n1, a, sizeof(a));
		nodename(p->port[i].n2, b, sizeof(b));
		fprintf(fp, "* port %d : %s %s (z0 = %g ohm)\n", i + 1, a, b, p->port[i].z0);
	}
	fprintf(fp, "* if the DC operating point fails on floating conductors, add a large shunt :\n");
	fprintf(fp, "* .options rshunt=1e12\n");

	// 導体・誘電体セル (R / C_e と Lp の直列)
	fprintf(fp, "*\n* cells : %d (series R or C_e + partial inductance)\n", ns);
	int nx = ns;                                   // 使った内部節点 X の番号
	for (int k = 0; k < ns; k++) {
		const seg_t *s = &p->seg[k];
		nodename(s->n1, a, sizeof(a));
		nodename(s->n2, b, sizeof(b));
		const double lkk = p->lp[(size_t)k * ns + k].r;
		if (s->diel) {
			if (p->diel[s->didx].npole > 0) nx = sp_excess(fp, &p->diel[s->didx], s->gfac, k + 1, a, nx);
			else fprintf(fp, "CE%d %s X%d %.16e\n", k + 1, a, k + 1, s->cexc);
			fprintf(fp, "LS%d X%d %s %.16e\n", k + 1, k + 1, b, lkk);
		}
		else if (s->res > 0) {
			fprintf(fp, "RS%d %s X%d %.16e\n", k + 1, a, k + 1, s->res);
			fprintf(fp, "LS%d X%d %s %.16e\n", k + 1, k + 1, b, lkk);
		}
		else {
			fprintf(fp, "LS%d %s %s %.16e\n", k + 1, a, b, lkk);
		}
	}

	// 相互部分インダクタンス
	int nk = 0, ndrop = 0;
	fprintf(fp, "*\n* mutual partial inductances (|k| > %g)\n", p->spkmin);
	for (int k = 0; k < ns; k++) {
		const double lkk = p->lp[(size_t)k * ns + k].r;
		for (int l = k + 1; l < ns; l++) {
			const double lll = p->lp[(size_t)l * ns + l].r;
			const double kv = p->lp[(size_t)k * ns + l].r / sqrt(lkk * lll);
			if (kv == 0) continue;
			if (fabs(kv) <= p->spkmin) {
				ndrop++;
				continue;
			}
			fprintf(fp, "KS%d_%d LS%d LS%d %.16e\n", k + 1, l + 1, k + 1, l + 1, kv);
			nk++;
		}
	}

	// 容量性 PEEC : Maxwell の容量行列を枝に分ける
	int ncap = 0;
	if (nc > 0) {
		fprintf(fp, "*\n* Maxwell capacitance (C = P^-1) : node-to-reference (row sum) and node-to-node (-C_ij)\n");
		for (int i = 0; i < nc; i++) {
			nodename(p->cellid[i], a, sizeof(a));
			double rs = 0;
			for (int j = 0; j < nc; j++) {
				rs += p->cmat[(size_t)i * nc + j].r;
			}
			if (p->cellid[i] != 0) {
				fprintf(fp, "CQ%d_0 %s 0 %.16e\n", i + 1, a, rs);
				ncap++;
			}
			for (int j = i + 1; j < nc; j++) {
				const double v = -p->cmat[(size_t)i * nc + j].r;
				if ((v == 0) || ((p->cellid[i] == 0) && (p->cellid[j] == 0))) continue;
				nodename(p->cellid[j], b, sizeof(b));
				fprintf(fp, "CQ%d_%d %s %s %.16e\n", i + 1, j + 1, a, b, v);
				ncap++;
			}
		}
	}

	// 入力の集中定数・電源・線路
	if ((p->nres + p->ncap + p->nind + p->nmut + p->nsrc + p->ntl + p->nml) > 0) {
		fprintf(fp, "*\n* lumped elements of the input\n");
	}
	for (int i = 0; i < p->nres; i++) {
		nodename(p->res[i].n1, a, sizeof(a));
		nodename(p->res[i].n2, b, sizeof(b));
		fprintf(fp, "RU%d %s %s %.16e\n", i + 1, a, b, p->res[i].val);
	}
	for (int i = 0; i < p->ncap; i++) {
		nodename(p->cap[i].n1, a, sizeof(a));
		nodename(p->cap[i].n2, b, sizeof(b));
		fprintf(fp, "CU%d %s %s %.16e\n", i + 1, a, b, p->cap[i].val);
	}
	for (int i = 0; i < p->nind; i++) {
		nodename(p->ind[i].n1, a, sizeof(a));
		nodename(p->ind[i].n2, b, sizeof(b));
		// 入力の名前は SPICE では使えないことがある (大文字と小文字、「,」「;」「=」、重複) ので番号で書く
		fprintf(fp, "* LU%d = %s\nLU%d %s %s %.16e\n", i + 1, p->ind[i].name, i + 1, a, b, p->ind[i].val);
	}
	for (int i = 0; i < p->nmut; i++) {
		fprintf(fp, "KU%d LU%d LU%d %.16e\n", i + 1, p->mut[i].l1 + 1, p->mut[i].l2 + 1, p->mut[i].k);
	}
	for (int i = 0; i < p->nsrc; i++) {
		nodename(p->src[i].n1, a, sizeof(a));
		nodename(p->src[i].n2, b, sizeof(b));
		fprintf(fp, "%cU%d %s %s AC %.16e %.16e\n", p->src[i].isvsrc ? 'V' : 'I', i + 1,
			a, b, p->src[i].amp, p->src[i].phase);
	}
	splossy_t lo;
	lo.fp = fp;
	lo.id = 0;
	lo.w1 = 2 * PI * 0.01 * freq_at(p, 0);
	lo.w2 = 2 * PI * 100 * freq_at(p, p->nfreq - 1);
	for (int i = 0; i < p->ntl; i++) {
		const tline_t *t = &p->tl[i];
		if (t->rlgc || (t->att != 1)) {
			// 導体 1 本の mtl として書く。一定減衰は R = Z0 α、G = α/Z0 の無ひずみ線路 (α = 片道の減衰 [Np]、長さ 1 とする)
			double m[6] = {t->l, t->c, t->r, t->rs, t->g, 0};
			if (!t->rlgc) {
				const double al = -log(t->att);
				m[0] = t->z0 * t->td;
				m[1] = t->td / t->z0;
				m[2] = t->z0 * al;
				m[3] = 0;
				m[4] = al / t->z0;
			}
			int nd[4] = {t->n1, t->n3, t->n2, t->n4};
			mtl_t e;
			memset(&e, 0, sizeof(e));
			e.n = 1;
			e.len = t->rlgc ? t->len : 1;
			e.l = &m[0];
			e.c = &m[1];
			e.r = &m[2];
			e.rs = &m[3];
			e.g = &m[4];
			e.cd = &m[5];
			e.tand = e.tandc = t->tand;
			memcpy(e.fd, t->fd, sizeof(e.fd));
			e.node = nd;
			fprintf(fp, "* tline %d : %d sections\n", i + 1, p->spsect);
			lo.nfit = 0;
			if (t->rlgc == 2) sp_fit(&lo, p, &e, t);
			sp_lossy(&lo, &e, p->spsect);
			continue;
		}
		nodename(t->n1, a, sizeof(a));
		nodename(t->n2, b, sizeof(b));
		nodename(t->n3, c, sizeof(c));
		nodename(t->n4, d, sizeof(d));
		fprintf(fp, "TU%d %s %s %s %s Z0=%.16e TD=%.16e\n", i + 1, a, b, c, d, t->z0, t->td);
	}
	// 多導体の線路 : 端 s (0 / 1) の導体 i は 端子 -> VM -> E ... E -> 基準、モード k の節点は M<b>_<k>_<s>
	for (int b1 = 0; b1 < p->nml; b1++) {
		const mtl_t *e = &p->ml[b1];
		const int n = e->n, bn = b1 + 1;
		if (lossy(e)) {
			fprintf(fp, "* mtl %d : %d sections\n", bn, p->spsect);
			lo.nfit = 0;
			if (e->xk != NULL) sp_fit(&lo, p, e, NULL);
			sp_lossy(&lo, e, p->spsect);
			continue;
		}
		double tv[MTL_MAXN * MTL_MAXN], zm[MTL_MAXN], td[MTL_MAXN];
		mtl_modes(e, tv, zm, td);
		fprintf(fp, "* mtl %d : %d modes\n", bn, n);
		for (int k = 0; k < n; k++) {
			fprintf(fp, "TM%d_%d M%d_%d_1 0 M%d_%d_2 0 Z0=%.16e TD=%.16e\n", bn, k + 1, bn, k + 1, bn, k + 1, zm[k], td[k]);
		}
		for (int s = 0; s < 2; s++) {
			nodename(e->node[(2 * n) + s], b, sizeof(b));
			for (int i = 0; i < n; i++) {
				nodename(e->node[(2 * i) + s], a, sizeof(a));
				fprintf(fp, "VM%d_%d_%d %s Y%d_%d_%d_1 0\n", bn, i + 1, s + 1, a, bn, i + 1, s + 1);
				for (int k = 0; k < n; k++) {
					fprintf(fp, "EM%d_%d_%d_%d Y%d_%d_%d_%d ", bn, i + 1, k + 1, s + 1, bn, i + 1, s + 1, k + 1);
					if (k < n - 1) fprintf(fp, "Y%d_%d_%d_%d", bn, i + 1, s + 1, k + 2);
					else fprintf(fp, "%s", b);
					fprintf(fp, " M%d_%d_%d 0 %.16e\n", bn, k + 1, s + 1, tv[(i * n) + k]);
					fprintf(fp, "FM%d_%d_%d_%d 0 M%d_%d_%d VM%d_%d_%d %.16e\n", bn, i + 1, k + 1, s + 1,
						bn, k + 1, s + 1, bn, i + 1, s + 1, tv[(i * n) + k]);
				}
			}
		}
	}
	fprintf(fp, ".end\n");
	fclose(fp);

	fprintf(fp_log, "spice : %s (%d cells, %d couplings, %d dropped with |k| <= %g, %d capacitors)\n",
		fn, ns, nk, ndrop, p->spkmin, ncap);
	if ((ns > 0) && !k_posdef(p)) {
		for (int k = 0; k < 2; k++) {
			fprintf(k ? fp_log : stdout, "%s\n", "*** warning : the partial inductance matrix in the spice netlist is not positive definite (.tran may diverge); reduce kmin or refine the cells");
		}
	}
	if (p->retardation || p->skin) {
		fprintf(fp_log, "*** warning : spice netlist holds quasi-static DC elements (retardation / skin effect not represented)\n");
	}
	return 0;
}
