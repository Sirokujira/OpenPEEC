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
直流の磁束鎖交数 λ、割線の L、磁気エネルギー W も同じ行に書く。割線の透磁率で線形とした Lp を L_s、直流の枝の電流を i、そのポートだけに 1 A 流したときの電流を i1 として
  λ = i1・L_s i、割線の L = i1・L_s i1 (ほかのポートの直流が無ければ λ/I)、
  W = i・L_s i/2 + Σ 体積 (J H/2 - ∫J dH)      (∫i dλ と同じ。線形なら L I²/2。J dH の積分は 0 から H まで)

dcspice = 1 なら λ(I) を SPICE の非線形インダクタのサブサーキット li.cir に書く。直流の抵抗 Rs と直列に、電流源 I(λ) を置き、λ は端子電圧を容量 Cf で積分して作る
(Cf = 最大の λ とするので、節点 f の電圧は λ/最大の λ)。I(λ) は表の点を結ぶ折れ線で、どの SPICE でも読めるように a + b x + Σ c |x - x_k| と書く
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

// ∫J dH (0 から h まで) [J/m^3]
double sat_g(const satc_t *c, double h)
{
	if (c->n <= 0) {
		const double a = c->chi0 * MU0 / c->js, x = a * h;
		// 小さい x では h - ln(1 + x)/a が桁落ちする
		if (x < 1e-3) return c->js * h * x * (0.5 - (x * ((1.0 / 3) - (x * (0.25 - (0.2 * x))))));
		return c->js * (h - (log1p(x) / a));
	}
	double s = 0;
	for (int k = 0; k < c->n; k++) {
		if (h <= c->h[k]) return s;
		const double w = c->h[k + 1] - c->h[k], t = fmin(1, (h - c->h[k]) / w), t2 = t * t, t3 = t2 * t, t4 = t3 * t;
		const double b = t3 - (0.5 * t4);
		s += w * ((c->j[k] * (t - b)) + (c->j[k + 1] * b) + (c->d[k] * w * ((0.5 * t2) - (2 * t3 / 3) + (0.25 * t4))) + (c->d[k + 1] * w * ((0.25 * t4) - (t3 / 3))));
	}
	return (h > c->h[c->n]) ? s + (c->j[c->n] * (h - c->h[c->n])) : s;
}

// 物体 body (0 始まり) の曲線。NULL = 線形
const satc_t *sat_curve(const peec_t *p, int body)
{
	const satc_t *c = NULL;
	for (int k = 0; k < p->nsat; k++) {
		if (p->sat[k].body == body + 1) c = &p->sat[k];
	}
	return c;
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

// 直流の解 cur [nunknown] (枝の電流は &cur[offS])。0 = 正常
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
	for (int j = 0; j < n; j++) cur[j] = 0;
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
		for (int j = 0; j < n; j++) cur[j] += p->dc[k].amp * b[j].r;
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
		cv[o] = sat_curve(p, o);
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
		p->mbody[o].chs = chi[o];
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
	double *cur = (double *)malloc(((size_t)p->nunknown + 1) * sizeof(double));
	if (cur == NULL) {
		printf("%s\n", "*** memory allocation error (dcbias)");
		return 1;
	}
	const int ret = dc_current(p, cur, fp_log) || bias_at(p, &cur[p->offS], freq_at(p, 0), fp_log);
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

/*
磁性体を除いた回路の、直流の解 a と b [nunknown] についての a・L b : 導体の部分インダクタンス、表皮効果の内部インダクタンス (直流の値)、inductor / mutual。
tline / mtl は、単位長さあたりの L (Z0 と遅延で与えた線路は Z0 x 遅延) の分だけ
*/
static double flux_form(const peec_t *p, const double *a, const double *b)
{
	const int ns = p->nseg;
	const d_complex_t *lp = msurf_lp0(p);
	double s = 0;
	for (int i = 0; i < p->nind; i++) s += p->ind[i].val * a[p->offL + i] * b[p->offL + i];
	for (int i = 0; i < p->nmut; i++) {
		const int l1 = p->mut[i].l1, l2 = p->mut[i].l2;
		const double m = p->mut[i].k * sqrt(p->ind[l1].val * p->ind[l2].val);
		s += m * ((a[p->offL + l1] * b[p->offL + l2]) + (a[p->offL + l2] * b[p->offL + l1]));
	}
	for (int i = 0; i < p->ntl; i++) {
		const tline_t *t = &p->tl[i];
		s += (t->rlgc ? t->l * t->len : t->z0 * t->td) * a[p->offT + (2 * i)] * b[p->offT + (2 * i)];
	}
	for (int k = 0; k < p->nml; k++) {
		const mtl_t *e = &p->ml[k];
		for (int i = 0; i < e->n; i++) {
			for (int j = 0; j < e->n; j++) s += e->len * e->l[(i * e->n) + j] * a[e->off + i] * b[e->off + j];
		}
	}
	for (int k = 0; k < ns; k++) {
		double t = 0;
		for (int j = 0; j < ns; j++) t += lp[((size_t)k * ns) + j].r * b[p->offS + j];
		if (p->skin && !p->seg[k].diel) t += zint_seg(&p->seg[k], SAT_FDC).i / (2 * PI * SAT_FDC) * b[p->offS + k];
		s += a[p->offS + k] * t;
	}
	return s;
}

// 動作点 (bias_at() の後) の磁性体の分。q は msurf_dcq() と同じ、s = Σ 体積 (J H/2 - ∫J dH)。ve [nb] は作業域
static int core_flux(peec_t *p, const double *cur, const double *c1, int self, double *ve, double q[3], double *s)
{
	if (p->vsf != NULL) return satv_dcq(p, cur, c1, self, q, s);
	*s = 0;
	if (msurf_dcq(p, cur, c1, self, q, ve)) return 1;
	for (int o = 0; o < p->nmbody; o++) {
		const satc_t *c = sat_curve(p, o);
		const double h = p->mbody[o].hdc;
		if (c != NULL) *s += ve[o] * ((0.5 * MU0 * p->mbody[o].chs * h * h) - sat_g(c, h));
	}
	return 0;
}

// λ(I) の表 (xl、fx [nd + 1]) を非線形インダクタのサブサーキットに書く (dcspice)。rdc = ポートの直流の抵抗、oth = ほかのポートに直流がある
static int li_spice(const peec_t *p, int nd, const double *xl, const double *fx, double rdc, int oth, FILE *fp_log)
{
	int m = 0, ret = 1;
	FILE *fp = NULL;
	double *ci = (double *)malloc((size_t)4 * (nd + 2) * sizeof(double));
	if (ci == NULL) {
		printf("%s\n", "*** memory allocation error (dcspice)");
		return 1;
	}
	double *cf = &ci[2 * (nd + 2)];
	const int up = (xl[nd] > xl[0]);
	if (oth) {
		// そのまま (電流の昇順)。I = 0 の λ を引く
		for (int i = 0; i <= nd; i++) {
			ci[m] = xl[up ? i : nd - i];
			cf[m++] = fx[up ? i : nd - i];
		}
		int k = 0;
		while ((k < m - 2) && (ci[k + 1] < 0)) k++;
		const double f0 = cf[k] - (ci[k] * (cf[k + 1] - cf[k]) / (ci[k + 1] - ci[k]));
		for (int i = 0; i < m; i++) cf[i] -= f0;
	}
	else {
		// λ は電流の奇関数 : 範囲の広い側の点と原点を、逆の側へ写す
		const double sg = (fabs(xl[nd]) > fabs(xl[0])) ? ((xl[nd] > 0) ? 1 : -1) : ((xl[0] > 0) ? 1 : -1);
		const int inc = (sg * (xl[nd] - xl[0]) > 0);
		int q = 0;
		for (int i = 0; i <= nd; i++) q += (sg * xl[i] > 0);
		ci[q] = cf[q] = 0;
		for (int i = 0; i <= nd; i++) {
			const int j = inc ? i : nd - i;
			if (!(sg * xl[j] > 0)) continue;
			m++;
			ci[q + m] = sg * xl[j];
			cf[q + m] = sg * fx[j];
			ci[q - m] = -ci[q + m];
			cf[q - m] = -cf[q + m];
		}
		m = (2 * q) + 1;
	}
	for (int i = 1; i < m; i++) {
		if (!(cf[i] > cf[i - 1])) {
			printf("%s\n", "*** dcspice : the flux linkage does not increase with the current");
			goto done;
		}
	}
	// 折れ線の誤差の目安 : 1 点おきの折れ線が間の点から外れる量の 1/4
	double er = 0;
	for (int i = 1; i < m - 1; i++) {
		er = fmax(er, 0.25 * fabs(ci[i] - ci[i - 1] - ((ci[i + 1] - ci[i - 1]) * (cf[i] - cf[i - 1]) / (cf[i + 1] - cf[i - 1]))));
	}
	const double im = fmax(fabs(ci[0]), fabs(ci[m - 1])), fm = fmax(fabs(cf[0]), fabs(cf[m - 1]));
	er /= im;

	fp = fopen(FN_LICIR, "w");
	if (fp == NULL) {
		printf("*** file %s open error.\n", FN_LICIR);
		goto done;
	}
	fprintf(fp, "* OpenPEEC : saturable inductor seen from port %d (flux linkage versus DC current)\n", p->dsport + 1);
	fprintf(fp, "* %d points, %.6g A to %.6g A, straight lines between the points and beyond both ends\n", m, ci[0], ci[m - 1]);
	fprintf(fp, "* Rs = DC resistance. No skin effect, core loss or capacitance\n");
	for (int k = 0; oth && (k < p->ndc); k++) {
		if (p->dc[k].port != p->dsport) fprintf(fp, "* port %d is held at %.6g A\n", p->dc[k].port + 1, p->dc[k].amp);
	}
	fprintf(fp, "* usage : X1 n1 n2 PEECLSAT\n.subckt PEECLSAT p n\n");
	if (rdc > 0) fprintf(fp, "Rs p a %.12e\n", rdc);
	else fprintf(fp, "Vs p a 0\n");
	fprintf(fp, "* V(f) = flux linkage / %.12e Wb\nGf 0 f a n 1\nCf f 0 %.12e IC=0\nRf f 0 1e12\n", fm, fm);
	// 傾き s_k の折れ線 : b = (最初 + 最後の傾き)/2、c_k = (s_k - s_(k-1))/2
	double s0 = 0, sa = 0, sb = 0, a;
	for (int i = 0; i < m - 1; i++) {
		const double s = (ci[i + 1] - ci[i]) * fm / (cf[i + 1] - cf[i]);
		if (i == 0) sa = s;
		sb = s;
	}
	const double b = 0.5 * (sa + sb);
	a = ci[0] - (b * cf[0] / fm);
	for (int i = 0; i < m - 1; i++) {
		const double s = (ci[i + 1] - ci[i]) * fm / (cf[i + 1] - cf[i]);
		if (i > 0) a -= 0.5 * (s - s0) * (cf[i] - cf[0]) / fm;
		s0 = s;
	}
	fprintf(fp, "Bl a n I=(%.15e)+(%.15e)*V(f)\n", a, b);
	for (int i = 0; i < m - 1; i++) {
		const double s = (ci[i + 1] - ci[i]) * fm / (cf[i + 1] - cf[i]);
		if (i > 0) fprintf(fp, "++(%.15e)*abs(V(f)-(%.15e))\n", 0.5 * (s - s0), cf[i] / fm);
		s0 = s;
	}
	fprintf(fp, ".ends PEECLSAT\n");
	fprintf(fp_log, "dcspice : %s, %d points, Rs = %.5e ohm, error of the straight lines about %.1e of the maximum current\n", FN_LICIR, m, rdc, er);
	if (er > 0.005) {
		static const char msg[] = "*** warning : dcspice : the table of the flux linkage is coarse (use more points in dcsweep)";
		printf("%s\n", msg);
		fprintf(fp_log, "%s\n", msg);
	}
	ret = 0;
done:
	if (fp != NULL) fclose(fp);
	free(ci);
	return ret;
}

// 直流を振って、動作点ごとの小信号の L と R、直流の磁束鎖交数などを li.csv に書く (dcsweep、sat_bias の前に呼ぶ)。
// ほかのポートの直流は dcbias のまま。枝の直流は電流について線形なので 2 回だけ解く
int sat_sweep(peec_t *p, FILE *fp_log)
{
	const int n = p->nunknown, np = p->nport, ns = p->nseg, nd = p->dsdiv;
	if (nd <= 0) return 0;
	const double f = (p->dsfreq > 0) ? p->dsfreq : freq_at(p, 0);
	int ret = 1;
	FILE *fp = NULL;
	double *c0 = (double *)malloc((((size_t)2 * n) + ns + p->nmbody + 1) * sizeof(double));
	double *am = (double *)malloc((size_t)p->ndc * sizeof(double)), *xl = (double *)malloc((size_t)6 * (nd + 1) * sizeof(double));
	d_complex_t *a = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t)), *b = (d_complex_t *)malloc((size_t)n * sizeof(d_complex_t));
	d_complex_t *z = (d_complex_t *)malloc((size_t)np * sizeof(d_complex_t));
	int *piv = (int *)malloc((size_t)n * sizeof(int));
	if ((c0 == NULL) || (am == NULL) || (xl == NULL) || (a == NULL) || (b == NULL) || (z == NULL) || (piv == NULL)) {
		printf("%s\n", "*** memory allocation error (dcsweep)");
		goto done;
	}
	double *c1 = &c0[n], *cur = &c0[2 * (size_t)n], *ve = &cur[ns], *li = &xl[nd + 1], *ri = &xl[2 * (nd + 1)], *fx = &xl[3 * (nd + 1)], *lc = &xl[4 * (nd + 1)], *wm = &xl[5 * (nd + 1)];
	for (int k = 0; k < p->ndc; k++) am[k] = p->dc[k].amp;
	int bad = 0;
	for (int t = 0; t < 2; t++) {
		for (int k = 0; k < p->ndc; k++) p->dc[k].amp = (p->dc[k].port == p->dsport) ? t : (t ? 0 : am[k]);
		bad = bad || dc_current(p, t ? c1 : c0, fp_log);
	}
	for (int k = 0; k < p->ndc; k++) p->dc[k].amp = am[k];
	if (bad) goto done;
	// 磁性体を除いた分は電流の 2 次式
	const double e00 = flux_form(p, c0, c0), e01 = flux_form(p, c1, c0), e11 = flux_form(p, c1, c1);
	int oth = 0;
	for (int k = 0; k < p->ndc; k++) oth = oth || ((p->dc[k].port != p->dsport) && (am[k] != 0));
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
	fprintf(fp, ",flux[Wb],Lsec[H],energy[J]\n");
	fprintf(fp_log, "=== DC sweep of port %d (%d points, f = %.5e Hz) ===\n", p->dsport + 1, nd + 1, f);
	fprintf(fp_log, "%13s %13s %13s %8s %13s %13s %13s\n", "I[A]", "L[H]", "R[ohm]", "L/L0", "flux[Wb]", "Lsec[H]", "energy[J]");
	int k0 = 0;
	for (int i = 0; i <= nd; i++) {
		xl[i] = p->dsi[0] + ((p->dsi[1] - p->dsi[0]) * i / nd);
		// 範囲が 0 をまたぐとき、丸めで 0 からずれた点は 0 とする
		if (fabs(xl[i]) < 1e-12 * (fabs(p->dsi[0]) + fabs(p->dsi[1]))) xl[i] = 0;
		for (int j = 0; j < ns; j++) cur[j] = c0[p->offS + j] + (xl[i] * c1[p->offS + j]);
		const int self = oth || (xl[i] == 0);
		double q[3], s;
		if (bias_at(p, cur, f, NULL) || zin_at(p, f, a, b, piv, z) || core_flux(p, cur, &c1[p->offS], self, ve, q, &s)) {
			printf("*** dcsweep : failed at %g A\n", xl[i]);
			fprintf(fp_log, "*** dcsweep : failed at %g A\n", xl[i]);
			goto done;
		}
		fprintf(fp, "%.9e", xl[i]);
		for (int k = 0; k < np; k++) fprintf(fp, ",%.9e,%.9e", z[k].i / (2 * PI * f), z[k].r);
		for (int o = 0; o < p->nmbody; o++) fprintf(fp, ",%.9e,%.9e", p->mbody[o].hdc, p->mbody[o].bdc);
		fx[i] = e01 + (xl[i] * e11) + q[1];
		lc[i] = self ? e11 + q[2] : fx[i] / xl[i];
		wm[i] = (0.5 * (e00 + (xl[i] * ((2 * e01) + (xl[i] * e11))) + q[0])) + s;
		fprintf(fp, ",%.9e,%.9e,%.9e\n", fx[i], lc[i], wm[i]);
		li[i] = z[p->dsport].i / (2 * PI * f);
		ri[i] = z[p->dsport].r;
		if (fabs(xl[i]) < fabs(xl[k0])) k0 = i;
	}
	for (int i = 0; i <= nd; i++) fprintf(fp_log, "%13.5e %13.5e %13.5e %8.4f %13.5e %13.5e %13.5e\n", xl[i], li[i], ri[i], li[i] / li[k0], fx[i], lc[i], wm[i]);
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
	if (p->dcspice) {
		const int i1 = p->nodemap[p->port[p->dsport].n1], i2 = p->nodemap[p->port[p->dsport].n2];
		if (li_spice(p, nd, xl, fx, ((i1 < 0) ? 0 : c1[i1]) - ((i2 < 0) ? 0 : c1[i2]), oth, fp_log)) goto done;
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
