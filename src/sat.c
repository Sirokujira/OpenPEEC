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

dcsweep = ポート番号 I1 I2 分割数 [周波数] は、1 個のポートの直流を振って 1. から 3. を繰り返し、小信号の L と R を li.csv に書く。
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

// 直流の |H| [A/m] での損失の倍率 (dcloss) : 点の間は直線、最後の点から先は一定
double dcl_factor(const dcl_t *c, double h)
{
	if (h >= c->h[c->n]) return c->f[c->n];
	int k = 0;
	while (h >= c->h[k + 1]) k++;
	return c->f[k] + ((c->f[k + 1] - c->f[k]) * (h - c->h[k]) / (c->h[k + 1] - c->h[k]));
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

// 枝の直流 cur [nseg] から動作点を求め、周波数 f の p->lp を動作点での小信号の値にする。0 = 正常
// fp_log = NULL なら表も sat.csv も書かない (dcsweep の途中の点)
static int bias_at(peec_t *p, const double *cur, double f, FILE *fp_log)
{
	const int nb = p->nmbody;
	int ret = 1, it = 0;
	double *chi = (double *)malloc((size_t)5 * nb * sizeof(double));
	const satc_t **cv = (const satc_t **)calloc((size_t)nb, sizeof(satc_t *));
	if ((chi == NULL) || (cv == NULL)) {
		printf("%s\n", "*** memory allocation error (dcbias)");
		goto done;
	}
	double *h = &chi[nb], *chp = &chi[2 * nb], *hp = &chi[3 * nb], *be = &chi[4 * nb];
	for (int o = 0; o < nb; o++) {
		for (int k = 0; k < p->nsat; k++) {
			if (p->sat[k].body == o + 1) cv[o] = &p->sat[k];
		}
		chi[o] = (cv[o] != NULL) ? cv[o]->chi0 : (msurf_mu0(&p->mbody[o]) - 1);
		be[o] = 0;
	}
	if (p->satn > 0) {
		// 場所ごとの飽和 : 要素ごとに解く
		if (fp_log != NULL) slope_check(p, cv, fp_log);
		ret = satv_bias(p, cur, cv, f, fp_log);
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
		p->mbody[o].hdc = h[o];
		p->mbody[o].bdc = MU0 * (1 + chi[o]) * h[o];
		be[o] = MU0 * chi[o];
		if (cv[o] != NULL) {
			double dj;
			sat_j(cv[o], h[o], &dj);
			be[o] = dj;
			const double c0 = cv[o]->chi0;
			p->mbody[o].satk = fmax(dj / (MU0 * c0), 1e-15);
		}
	}
	if (fp_log != NULL) {
		slope_check(p, cv, fp_log);
		fprintf(fp_log, "=== DC bias of the magnetic bodies (%d iterations) ===\n", it);
		fprintf(fp_log, "%5s %13s %13s %13s %13s %13s\n", "body", "rms|H|[A/m]", "B(H)[T]", "mu_initial", "mu_secant", "mu_incr");
		for (int o = 0; o < nb; o++) {
			fprintf(fp_log, "%5d %13.5e %13.5e %13.5e %13.5e %13.5e%s\n", o + 1, h[o], MU0 * (1 + chi[o]) * h[o], (cv[o] != NULL) ? 1 + cv[o]->chi0 : 1 + chi[o], 1 + chi[o], 1 + (be[o] / MU0), (cv[o] == NULL) ? "  (linear)" : "");
		}
	}
	if ((fp_log != NULL) && p->dcfield) {
		d_complex_t *x = (d_complex_t *)malloc((size_t)msurf_nstate(p) * sizeof(d_complex_t));
		if ((x == NULL) || msurf_dc(p, cur, chi, x)) {
			printf("%s\n", "*** memory allocation error (dcfield)");
			free(x);
			goto done;
		}
		const int bad = output_bdc(p, cur, x, fp_log);
		free(x);
		if (bad) goto done;
	}
	msurf_reset(p);
	ret = msurf_freq(p, f);
done:
	free(chi);
	free((void *)cv);
	return ret;
}

// 動作点を求め、物体ごとの縮める比 mbody[].satk を決める (MNA の番号付けの後、掃引の前に呼ぶ)。
// 分散が無ければ、ここで 1 回だけ p->lp に足す (spice = 1 の出力はこの後)
int sat_bias(peec_t *p, FILE *fp_log)
{
	if (p->ndc <= 0) return 0;
	double *cur = (double *)malloc(((size_t)p->nseg + 1) * sizeof(double));
	if (cur == NULL) {
		printf("%s\n", "*** memory allocation error (dcbias)");
		return 1;
	}
	const int ret = dc_current(p, cur, fp_log) || bias_at(p, cur, freq_at(p, 0), fp_log);
	free(cur);
	return ret;
}

// 今の p->lp で、周波数 f の各ポートの Zin (ほかのポートは開放) を z [nport] に求める。a [n x n]、b [n]、piv [n] は作業域
static int zin_at(peec_t *p, double f, d_complex_t *a, d_complex_t *b, int *piv, d_complex_t *z)
{
	const int n = p->nunknown;
	mna_assemble(p, f, a);
	if (lu_decomp(n, a, piv) >= 0) {
		printf("*** dcsweep : singular matrix at f = %.5e Hz\n", f);
		return 1;
	}
	for (int k = 0; k < p->nport; k++) {
		mna_rhs_port(p, k, b);
		lu_solve(n, a, piv, b);
		const int i1 = p->nodemap[p->port[k].n1], i2 = p->nodemap[p->port[k].n2];
		z[k] = d_sub((i1 < 0) ? d_complex(0, 0) : b[i1], (i2 < 0) ? d_complex(0, 0) : b[i2]);
		if (!isfinite(z[k].r) || !isfinite(z[k].i)) {
			printf("*** dcsweep : non-finite solution at f = %.5e Hz\n", f);
			return 1;
		}
	}
	return 0;
}

// 直流を振って、動作点ごとの小信号の L と R を li.csv に書く (dcsweep、sat_bias の前に呼ぶ)。
// ほかのポートの直流は dcbias のまま。枝の直流は電流について線形なので 2 回だけ解く
int sat_sweep(peec_t *p, FILE *fp_log)
{
	const int n = p->nunknown, np = p->nport, ns = p->nseg, nd = p->dsdiv;
	if (nd <= 0) return 0;
	const double f = (p->dsfreq > 0) ? p->dsfreq : freq_at(p, 0);
	int ret = 1;
	FILE *fp = NULL;
	double *c0 = (double *)malloc(((size_t)3 * ns + 1) * sizeof(double));
	double *am = (double *)malloc((size_t)p->ndc * sizeof(double)), *xl = (double *)malloc((size_t)3 * (nd + 1) * sizeof(double));
	d_complex_t *a = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t)), *b = (d_complex_t *)malloc((size_t)n * sizeof(d_complex_t));
	d_complex_t *z = (d_complex_t *)malloc((size_t)np * sizeof(d_complex_t));
	int *piv = (int *)malloc((size_t)n * sizeof(int));
	if ((c0 == NULL) || (am == NULL) || (xl == NULL) || (a == NULL) || (b == NULL) || (z == NULL) || (piv == NULL)) {
		printf("%s\n", "*** memory allocation error (dcsweep)");
		goto done;
	}
	double *c1 = &c0[ns], *cur = &c0[2 * (size_t)ns], *li = &xl[nd + 1], *ri = &xl[2 * (nd + 1)];
	for (int k = 0; k < p->ndc; k++) am[k] = p->dc[k].amp;
	int bad = 0;
	for (int t = 0; t < 2; t++) {
		for (int k = 0; k < p->ndc; k++) p->dc[k].amp = (p->dc[k].port == p->dsport) ? t : (t ? 0 : am[k]);
		bad = bad || dc_current(p, t ? c1 : c0, fp_log);
	}
	for (int k = 0; k < p->ndc; k++) p->dc[k].amp = am[k];
	if (bad) goto done;
	for (int k = 0; k < p->nml; k++) {
		if (xs_toobig(&p->ml[k], f)) goto done;
	}
	// 曲面の誘電体の損失・分散 : 電位係数が周波数による
	if ((p->ndbody > 0) && dsurf_lossy(p) && pot_fill(p, f, fp_log)) goto done;
	if ((p->offQ < p->nunknown) && (p->ndbody > 0) && dsurf_lowrank(p, f)) goto done;

	fp = fopen(FN_LI, "w");
	if (fp == NULL) {
		printf("*** file %s open error.\n", FN_LI);
		goto done;
	}
	fprintf(fp, "%s", "I[A]");
	for (int k = 0; k < np; k++) fprintf(fp, ",L%d[H],R%d[ohm]", k + 1, k + 1);
	for (int o = 0; o < p->nmbody; o++) fprintf(fp, ",absH%d[A/m],absB%d[T]", o + 1, o + 1);
	fprintf(fp, "\n");
	fprintf(fp_log, "=== DC sweep of port %d (%d points, f = %.5e Hz) ===\n", p->dsport + 1, nd + 1, f);
	fprintf(fp_log, "%13s %13s %13s %8s\n", "I[A]", "L[H]", "R[ohm]", "L/L0");
	int k0 = 0;
	for (int i = 0; i <= nd; i++) {
		xl[i] = p->dsi[0] + ((p->dsi[1] - p->dsi[0]) * i / nd);
		// 範囲が 0 をまたぐとき、丸めで 0 からずれた点は 0 とする
		if (fabs(xl[i]) < 1e-12 * (fabs(p->dsi[0]) + fabs(p->dsi[1]))) xl[i] = 0;
		for (int j = 0; j < ns; j++) cur[j] = c0[j] + (xl[i] * c1[j]);
		if (bias_at(p, cur, f, NULL) || zin_at(p, f, a, b, piv, z)) {
			printf("*** dcsweep : failed at %g A\n", xl[i]);
			fprintf(fp_log, "*** dcsweep : failed at %g A\n", xl[i]);
			goto done;
		}
		fprintf(fp, "%.9e", xl[i]);
		for (int k = 0; k < np; k++) fprintf(fp, ",%.9e,%.9e", z[k].i / (2 * PI * f), z[k].r);
		for (int o = 0; o < p->nmbody; o++) fprintf(fp, ",%.9e,%.9e", p->mbody[o].hdc, p->mbody[o].bdc);
		fprintf(fp, "\n");
		li[i] = z[p->dsport].i / (2 * PI * f);
		ri[i] = z[p->dsport].r;
		if (fabs(xl[i]) < fabs(xl[k0])) k0 = i;
	}
	for (int i = 0; i <= nd; i++) fprintf(fp_log, "%13.5e %13.5e %13.5e %8.4f\n", xl[i], li[i], ri[i], li[i] / li[k0]);
	// L0 (|I| が最小の点の L) から決まった割合だけ下がる電流 : 両側へ順に見て、点の間は直線で補間
	static const double drop[] = {0.1, 0.2, 0.3, 0.5};
	fprintf(fp_log, "L0 = %.5e H at I = %.5e A\n", li[k0], xl[k0]);
	for (int k = 0; (li[k0] > 0) && (k < 4); k++) {
		const double lt = (1 - drop[k]) * li[k0];
		for (int d = -1; d <= 1; d += 2) {
			int i = k0;
			while ((i >= 0) && (i <= nd) && (li[i] > lt)) i += d;
			if ((i < 0) || (i > nd)) continue;
			fprintf(fp_log, "L = L0 - %2.0f %% at I = %.5e A\n", 100 * drop[k], xl[i - d] + ((xl[i] - xl[i - d]) * (li[i - d] - lt) / (li[i - d] - li[i])));
		}
	}
	ret = 0;
done:
	if (fp != NULL) fclose(fp);
	free(c0);
	free(am);
	free(xl);
	free(a);
	free(b);
	free(z);
	free(piv);
	return ret;
}
