/*
sat.c

磁性体の飽和 (直流重畳) : dcbias = ポート番号 電流[A]、bsat = Bs [物体番号]、bhcurve = 物体番号 H1 B1 H2 B2 ...

1. 直流 : ポートに直流を流したときの枝の電流を、導体の抵抗で決まる分流として 1 回求める。
2. 動作点 : 物体ごとに一様な比透磁率 μ_sec = B/(μ0 H) を置き、物体の中の |H| の実効値 (体積平均) が B-H 曲線の上に載るまで繰り返す。
3. 交流 : 動作点での微分透磁率 μ_inc = (dB/dH)/μ0 を使う。元の複素透磁率 μ(f) は、曲線の H = 0 の傾き μ_i に対する比で縮める :
     μ(f) - 1  <-  (μ(f) - 1) (μ_inc - 1)/(μ_i - 1)

曲線は磁気分極 J(H) = B - μ0 H で持つ。J は H について単調に増えるので、μ_sec も μ_inc も 1 以上。
  bsat    : J = Js x/(1 + x)、x = (μr - 1) μ0 H/Js (Froehlich-Kennelly。小さい H で μr、大きい H で Js)
  bhcurve : 表を単調な 3 次式 (Fritsch-Carlson) で補間。最後の点から先は飽和 (J 一定) とみなす

繰り返しは、物体ごとに 1/H = α + β χ (一様に磁化した物体の反磁界の式。β は直前の 2 回から決める) と曲線の交点へ進む。
空隙のない芯では β = 0、空隙や開いた芯では β > 0 で、どちらも単純な代入より速く、振動しない。
*/

#include "peec.h"

#define SAT_MAXIT 200
#define SAT_TOL   1e-10
#define SAT_FDC   1e-4        // 直流とみなす周波数 [Hz]

// 曲線を決める : 比透磁率 mur (低周波の実部) と、表なら補間の傾き。0 = 正常
int sat_setup(satc_t *c, double mur)
{
	if (c->n <= 0) {
		c->chi0 = mur - 1;
		return (c->chi0 <= 0);
	}
	// 節点 0 は原点。j = B - μ0 H、傾き dj/dH
	double s[CW_MAX + 1];
	const int n = c->n;
	for (int k = 0; k < n; k++) {
		const double dh = c->h[k + 1] - c->h[k];
		if (!(dh > 0)) return 1;
		s[k] = (c->j[k + 1] - c->j[k]) / dh;
		if (s[k] < -1e-9 * MU0) return 1;     // B の傾きが μ0 より小さい
		if (s[k] < 0) s[k] = 0;
	}
	for (int k = 1; k < n; k++) {
		const double h0 = c->h[k] - c->h[k - 1], h1 = c->h[k + 1] - c->h[k];
		const double w0 = (2 * h1) + h0, w1 = h1 + (2 * h0);
		c->d[k] = ((s[k - 1] > 0) && (s[k] > 0)) ? (w0 + w1) / ((w0 / s[k - 1]) + (w1 / s[k])) : 0;
	}
	// 原点は 3 点の片側の式 (傾きが減っていく曲線で、途中がふくらまないように)、最後の点から先は飽和
	c->d[0] = s[0];
	if (n > 1) {
		const double h0 = c->h[1], h1 = c->h[2] - c->h[1];
		c->d[0] = fmin(fmax((((2 * h0) + h1) * s[0] - (h0 * s[1])) / (h0 + h1), 0), 3 * s[0]);
	}
	c->d[n] = 0;
	c->chi0 = c->d[0] / MU0;
	return (c->chi0 <= 0);
}

// 磁気分極 J(H) [T] と傾き dJ/dH (H ≥ 0)
double sat_j(const satc_t *c, double h, double *dj)
{
	if (c->n <= 0) {
		const double x = c->chi0 * MU0 * h / c->js;
		*dj = c->chi0 * MU0 / ((1 + x) * (1 + x));
		return c->js * x / (1 + x);
	}
	if (h >= c->h[c->n]) {
		*dj = 0;
		return c->j[c->n];
	}
	int k = 0;
	while (h >= c->h[k + 1]) k++;
	const double w = c->h[k + 1] - c->h[k], t = (h - c->h[k]) / w, u = 1 - t;
	const double a = c->j[k], b = c->j[k + 1], da = c->d[k] * w, db = c->d[k + 1] * w;
	*dj = ((6 * t * u * (b - a)) + (da * u * (1 - (3 * t))) + (db * t * ((3 * t) - 2))) / w;
	if (*dj < 0) *dj = 0;
	return (a * u * u * (1 + (2 * t))) + (b * t * t * (3 - (2 * t))) + (da * t * u * u) - (db * t * t * u);
}

// χ = J/(μ0 H)
static double sat_chi(const satc_t *c, double h)
{
	double dj;
	if (h <= 0) return c->chi0;
	return sat_j(c, h, &dj) / (MU0 * h);
}

// α H + β J(H)/μ0 = 1 の解 (左辺は単調増加)
static double sat_cross(const satc_t *c, double al, double be)
{
	double lo = 0, hi = 1 / al, dj;
	for (int k = 0; k < 200; k++) {
		const double h = 0.5 * (lo + hi);
		if ((h <= lo) || (h >= hi)) break;
		if ((al * h) + (be * sat_j(c, h, &dj) / MU0) > 1) hi = h;
		else lo = h;
	}
	return 0.5 * (lo + hi);
}

// 直流の枝の電流 cur [nseg]。0 = 正常
static int dc_current(const peec_t *p, double *cur, FILE *fp_log)
{
	const int n = p->nunknown;
	int ret = 1;
	d_complex_t *a = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t));
	d_complex_t *b = (d_complex_t *)malloc((size_t)n * sizeof(d_complex_t));
	int *piv = (int *)malloc((size_t)n * sizeof(int));
	if ((a == NULL) || (b == NULL) || (piv == NULL)) {
		printf("%s\n", "*** memory allocation error (dcbias)");
		goto done;
	}
	mna_assemble(p, SAT_FDC, a);
	if (lu_decomp(n, a, piv) >= 0) {
		printf("%s\n", "*** dcbias : singular matrix at DC (floating node?)");
		goto done;
	}
	for (int j = 0; j < p->nseg; j++) cur[j] = 0;
	for (int k = 0; k < p->ndc; k++) {
		const port_t *e = &p->port[p->dc[k].port];
		mna_rhs_port(p, p->dc[k].port, b);
		lu_solve(n, a, piv, b);
		const int i1 = p->nodemap[e->n1], i2 = p->nodemap[e->n2];
		const d_complex_t v = d_sub((i1 < 0) ? d_complex(0, 0) : b[i1], (i2 < 0) ? d_complex(0, 0) : b[i2]);
		// 容量だけでつながったポートには直流が流れない
		if (!(fabs(v.i) <= 1e3 + fabs(v.r))) {
			printf("*** dcbias : port %d has no DC path\n", p->dc[k].port + 1);
			goto done;
		}
		for (int j = 0; j < p->nseg; j++) cur[j] += p->dc[k].amp * b[p->offS + j].r;
	}
	ret = 0;
done:
	if (ret) fprintf(fp_log, "%s\n", "*** dcbias : failed");
	free(a);
	free(b);
	free(piv);
	return ret;
}

// 曲線の初めの傾きが物体の μr と違えば知らせる
static void slope_check(const peec_t *p, const satc_t **cv, FILE *fp_log)
{
	char str[256];
	for (int o = 0; o < p->nmbody; o++) {
		if (cv[o] == NULL) continue;
		const double mr = msurf_mu0(&p->mbody[o]), mc = 1 + cv[o]->chi0;
		if (fabs((mc / mr) - 1) <= 0.1) continue;
		snprintf(str, sizeof(str), "*** warning : body %d : the initial slope of bhcurve (mu_r = %.4g) differs from mu_r = %.4g of the body", o + 1, mc, mr);
		printf("%s\n", str);
		fprintf(fp_log, "%s\n", str);
	}
}

// 動作点を求め、物体ごとの縮める比 mbody[].satk を決める (MNA の番号付けの後、掃引の前に呼ぶ)
int sat_bias(peec_t *p, FILE *fp_log)
{
	const int nb = p->nmbody;
	if (p->ndc <= 0) return 0;
	int ret = 1, it = 0;
	double *cur = (double *)malloc(((size_t)p->nseg + 1) * sizeof(double));
	double *chi = (double *)malloc((size_t)5 * nb * sizeof(double));
	const satc_t **cv = (const satc_t **)calloc((size_t)nb, sizeof(satc_t *));
	if ((cur == NULL) || (chi == NULL) || (cv == NULL)) {
		printf("%s\n", "*** memory allocation error (dcbias)");
		goto done;
	}
	double *h = &chi[nb], *chp = &chi[2 * nb], *hp = &chi[3 * nb], *be = &chi[4 * nb];
	if (dc_current(p, cur, fp_log)) goto done;
	for (int o = 0; o < nb; o++) {
		for (int k = 0; k < p->nsat; k++) {
			if (p->sat[k].body == o + 1) cv[o] = &p->sat[k];
		}
		chi[o] = (cv[o] != NULL) ? cv[o]->chi0 : (msurf_mu0(&p->mbody[o]) - 1);
		be[o] = 0;
	}
	if (p->satn > 0) {
		// 場所ごとの飽和 : 要素ごとに解く
		slope_check(p, cv, fp_log);
		ret = satv_bias(p, cur, cv, fp_log);
		goto done;
	}
	for (it = 0; it < SAT_MAXIT; it++) {
		double err = 0;
		if (msurf_hrms(p, cur, chi, h)) goto done;
		for (int o = 0; o < nb; o++) {
			if (cv[o] != NULL) err = fmax(err, fabs((sat_chi(cv[o], h[o]) / chi[o]) - 1));
		}
		if (err <= SAT_TOL) break;
		for (int o = 0; o < nb; o++) {
			if ((cv[o] == NULL) || (h[o] <= 0)) continue;
			const double dx = (it > 0) ? chi[o] - chp[o] : 0;
			if (fabs(dx) > 1e-9 * chi[o]) be[o] = ((1 / h[o]) - (1 / hp[o])) / dx;
			// 0 ≤ β < 1/(H χ) (α > 0)
			be[o] = fmin(fmax(be[o], 0), (1 - 1e-12) / (h[o] * chi[o]));
			const double x = sat_cross(cv[o], (1 / h[o]) - (be[o] * chi[o]), be[o]);
			chp[o] = chi[o];
			hp[o] = h[o];
			chi[o] = sat_chi(cv[o], x);
			if (chi[o] < 1e-12) chi[o] = 1e-12;
		}
	}
	if (it >= SAT_MAXIT) {
		printf("*** dcbias : the operating point did not converge (%d iterations)\n", it);
		goto done;
	}

	for (int o = 0; o < nb; o++) {
		be[o] = MU0 * chi[o];
		if (cv[o] != NULL) {
			double dj;
			sat_j(cv[o], h[o], &dj);
			be[o] = dj;
			const double c0 = cv[o]->chi0;
			p->mbody[o].satk = fmax(dj / (MU0 * c0), 1e-15);
		}
	}
	slope_check(p, cv, fp_log);
	fprintf(fp_log, "=== DC bias of the magnetic bodies (%d iterations) ===\n", it);
	fprintf(fp_log, "%5s %13s %13s %13s %13s %13s\n", "body", "rms|H|[A/m]", "B(H)[T]", "mu_initial", "mu_secant", "mu_incr");
	for (int o = 0; o < nb; o++) {
		fprintf(fp_log, "%5d %13.5e %13.5e %13.5e %13.5e %13.5e%s\n", o + 1, h[o], MU0 * (1 + chi[o]) * h[o], (cv[o] != NULL) ? 1 + cv[o]->chi0 : 1 + chi[o], 1 + chi[o], 1 + (be[o] / MU0), (cv[o] == NULL) ? "  (linear)" : "");
	}
	// 分散が無ければ、ここで 1 回だけ p->lp に足す (spice = 1 の出力はこの後)
	ret = msurf_freq(p, freq_at(p, 0));
done:
	free(cur);
	free(chi);
	free((void *)cv);
	return ret;
}
