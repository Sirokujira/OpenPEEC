/*
gpmode.c

平行な 2 枚の地板 (groundplane を同じ軸に 2 行、間隔 D) の間の遅延グリーン関数

鏡像の級数 Σ ± e^{-jkR}/R は、遅延があると足し方では収束しない (面に垂直な電流は静的でも対数で発散する)。
Poisson の和公式で導波モードの和に直すと厳密に閉じる (z、z' は 1 枚目の面からの高さ、ρ は面内の距離) :

  面に平行な電流と電荷   G_D = (4/D) Σ_{n>=1} sin(nπz/D) sin(nπz'/D) K0(κn ρ)
  面に垂直な電流         G_N = (1/D) [ -jπ H0(2)(kρ) + 4 Σ_{n>=1} cos(nπz/D) cos(nπz'/D) K0(κn ρ) ]
  κn = √((nπ/D)^2 - k^2)、kD > nπ のモードは伝搬し K0(jxρ) = -j(π/2) H0(2)(xρ)

ρ → 0 では収束が遅いので、特異な静的部分は従来どおり鏡像の幾何積分 (partial.c の倍々の区間、k = 0) で持ち、
ここでは差 G(k) - G(0) だけを求める。差は 1/n^2 で減るので、先は Σ cos(nθ)/n^2 = π²/6 - πθ/2 + θ²/4 で閉じる。

G_N の静的な級数は発散するが、partial.c の求積は有限の Σ' 1/i = S で止まる。Σ_{i<=N} 1/i = ln N + γ なので
高さ Z = 2D e^{S-γ} で切ったことに当たり、その n = 0 の項は (2/D) ln(2Z/ρ)。これを引いて H0(2) に置き換える。
*/

#include "peec.h"

#define GM_EULER 0.57721566490153286
#define GM_NMAX  48             // ρ → 0 で 1 つずつ足すモードの数 (伝搬モードの数に上乗せする)

// J0, J1, Y0, Y1 (x > 0)
static void bessel_jy(double x, double *j0, double *j1, double *y0, double *y1)
{
	if (x < 12) {
		const double q = -0.25 * x * x, lg = log(0.5 * x) + GM_EULER;
		double t0 = 1, t1 = 0.5 * x, h = 0;
		double a0 = 1, a1 = t1, b0 = 0, b1 = 0.5 * t1;
		for (int k = 1; k <= 50; k++) {
			h += 1.0 / k;
			t0 *= q / ((double)k * k);
			t1 *= q / ((double)k * (k + 1));
			a0 += t0;
			a1 += t1;
			b0 += t0 * h;
			b1 += t1 * (h + (0.5 / (k + 1)));
		}
		*j0 = a0;
		*j1 = a1;
		*y0 = (2 / PI) * ((lg * a0) - b0);
		*y1 = (2 / PI) * ((lg * a1) - b1 - (1 / x));
		return;
	}
	for (int m = 0; m < 2; m++) {
		// Hankel の漸近展開 (項が増え始めたら止める)
		double p = 1, q = 0, t = 1;
		for (int k = 1; k <= 30; k++) {
			const double s = t * (((4.0 * m) - ((2.0 * k) - 1) * ((2.0 * k) - 1)) / (8.0 * k * x));
			if (fabs(s) >= fabs(t)) break;
			t = s;
			if (k % 2) q += ((k % 4) == 1) ? t : -t;
			else       p += ((k % 4) == 2) ? -t : t;
		}
		const double ph = x - (0.5 * PI * m) - (0.25 * PI), a = sqrt(2 / (PI * x));
		*(m ? j1 : j0) = a * ((p * cos(ph)) - (q * sin(ph)));
		*(m ? y1 : y0) = a * ((p * sin(ph)) + (q * cos(ph)));
	}
}

// K0, K1 (x > 0)
static void bessel_k01(double x, double *k0, double *k1)
{
	if (x < 2) {
		const double q = 0.25 * x * x, lg = log(0.5 * x) + GM_EULER;
		double t0 = 1, t1 = 0.5 * x, h = 0;
		double a0 = 1, a1 = t1, b0 = 0, b1 = 0.5 * t1;
		for (int k = 1; k <= 16; k++) {
			h += 1.0 / k;
			t0 *= q / ((double)k * k);
			t1 *= q / ((double)k * (k + 1));
			a0 += t0;
			a1 += t1;
			b0 += t0 * h;
			b1 += t1 * (h + (0.5 / (k + 1)));
		}
		*k0 = b0 - (lg * a0);
		*k1 = (1 / x) + (lg * a1) - b1;
		return;
	}
	// ∫ e^{-x cosh t} {1, cosh t} dt の台形則 (二重指数的に減衰するので指数収束)
	double s0 = 0.5 * exp(-x), s1 = s0;
	for (int k = 1; k < 60; k++) {
		const double c = cosh(0.2 * k);
		if (x * (c - 1) > 40) break;
		const double e = exp(-x * c);
		s0 += e;
		s1 += c * e;
	}
	*k0 = 0.2 * s0;
	*k1 = 0.2 * s1;
}

// K0(κρ) と -d/dρ K0(κρ) = κ K1(κρ)。κ^2 = k2 < 0 なら伝搬モード
static void mode_k(double k2, double rho, d_complex_t *f, d_complex_t *g)
{
	const double ka = sqrt(fabs(k2)), x = ka * rho;
	if (k2 >= 0) {
		double k0, k1;
		bessel_k01((x > 1e-12) ? x : 1e-12, &k0, &k1);
		*f = d_complex(k0, 0);
		*g = d_complex(ka * k1, 0);
	}
	else {
		double j0 = 0, j1 = 0, y0 = 0, y1 = 0;
		bessel_jy((x > 1e-12) ? x : 1e-12, &j0, &j1, &y0, &y1);
		*f = d_complex(-0.5 * PI * y0, -0.5 * PI * j0);
		*g = d_complex(-0.5 * PI * ka * y1, -0.5 * PI * ka * j1);
	}
}

/*
G(k) - G(0) とその勾配

  gd[0] / gn[0] : G_D / G_N の差、  [1] : -∂/∂ρ、  [2] : -∂/∂z
  zc = partial.c の静的な級数を切った高さ Z (gp_zcut)
*/
void gp_mode(double D, double zc, double kw, double rho, double z, double zs, d_complex_t gd[3], d_complex_t gn[3])
{
	const double b = PI / D;
	const int nmax = GM_NMAX + (2 * (int)(kw / b));
	if (rho < 1e-6 * D) rho = 1e-6 * D;

	d_complex_t f, g, f0, g0;
	mode_k(-kw * kw, rho, &f, &g);
	gd[0] = gd[1] = gd[2] = d_complex(0, 0);
	gn[0] = d_rmul(2, d_sub(f, d_complex(log(2 * zc / rho), 0)));
	gn[1] = d_rmul(2, d_sub(g, d_complex(1 / rho, 0)));
	gn[2] = d_complex(0, 0);

	int n = 1;
	for (; n <= nmax; n++) {
		const double kn = n * b;
		if ((kn * rho > 40) && (kn > 2 * kw)) break;
		mode_k((kn * kn) - (kw * kw), rho, &f, &g);
		mode_k(kn * kn, rho, &f0, &g0);
		f = d_rmul(4, d_sub(f, f0));
		g = d_rmul(4, d_sub(g, g0));
		const double sz = sin(kn * z), cz = cos(kn * z), ss = sin(kn * zs), cs = cos(kn * zs);
		gd[0] = d_add(gd[0], d_rmul(sz * ss, f));
		gd[1] = d_add(gd[1], d_rmul(sz * ss, g));
		gd[2] = d_sub(gd[2], d_rmul(kn * cz * ss, f));
		gn[0] = d_add(gn[0], d_rmul(cz * cs, f));
		gn[1] = d_add(gn[1], d_rmul(cz * cs, g));
		gn[2] = d_add(gn[2], d_rmul(kn * sz * cs, f));
	}
	if (n > nmax) {
		// 残り : K0(κn ρ) - K0(nbρ) = (k^2/2 (nb)^2) x K1(x)、x = nbρ。x K1(x) は境目の値で代表する
		const double x = (nmax + 0.5) * b * rho;
		double k0, k1;
		bessel_k01(x, &k0, &k1);
		const double w = 4 * (0.5 * kw * kw / (b * b)) * x * k1;
		double t[2], dt[2];             // Σ_{n > nmax} cos(nθ)/n^2 と -d/dθ、θ = b |z ∓ zs|
		for (int m = 0; m < 2; m++) {
			const double u = b * (m ? (z + zs) : (z - zs)), th = fabs(u);
			double s = (PI * PI / 6) - (0.5 * PI * th) + (0.25 * th * th), d = (0.5 * PI) - (0.5 * th);
			for (int i = 1; i <= nmax; i++) {
				s -= cos(i * th) / ((double)i * i);
				d -= sin(i * th) / i;
			}
			t[m] = s;
			dt[m] = (u > 0) ? d : ((u < 0) ? -d : 0);
		}
		gd[0].r += 0.5 * w * (t[0] - t[1]);
		gd[2].r += 0.5 * w * b * (dt[0] - dt[1]);
		gn[0].r += 0.5 * w * (t[0] + t[1]);
		gn[2].r += 0.5 * w * b * (dt[0] + dt[1]);
	}
	for (int i = 0; i < 3; i++) {
		gd[i] = d_rmul(1 / D, gd[i]);
		gn[i] = d_rmul(1 / D, gn[i]);
	}
}

/*
観測点 x、源の点 y (実セルの座標) について、鏡像を除く面 m (平行な組のビットは 0) で写した源からの補正

  gd / gn [0]   : 面に平行な電流・電荷 / 垂直な電流に掛ける核の差 (符号 (-1)^|m| は含まない)
  gd / gn [1-3] : -grad (観測点について)

m = 0 のときは、呼び出し側が実セルの遅延 (e^{-jkR} - 1)/R を足しているのでその分を引く。
*/
void gp_corr(const peec_t *p, int m, double kw, const double *x, const double *y, d_complex_t gd[4], d_complex_t gn[4])
{
	const int a = p->gpax[p->gppair];
	double s[3] = {y[0], y[1], y[2]}, d[3];
	gp_pt(p, m, s);
	for (int c = 0; c < 3; c++) d[c] = x[c] - s[c];
	double r2 = 0;
	for (int c = 0; c < 3; c++) r2 += (c == a) ? 0 : (d[c] * d[c]);
	const double rho = sqrt(r2);
	d_complex_t u[3], v[3];
	gp_mode(p->gpd, gp_zcut(p), kw, rho, x[a] - p->gpc[p->gppair], s[a] - p->gpc[p->gppair], u, v);
	gd[0] = u[0];
	gn[0] = v[0];
	for (int c = 0; c < 3; c++) {
		const double e = (rho > 0) ? (d[c] / rho) : 0;
		gd[1 + c] = (c == a) ? u[2] : d_rmul(e, u[1]);
		gn[1 + c] = (c == a) ? v[2] : d_rmul(e, v[1]);
	}
	if (m != 0) return;

	const double r = sqrt(r2 + (d[a] * d[a])), q = kw * r;
	d_complex_t h, w;               // (e^{-jq} - 1)/R と、-grad = w (x - y)
	if (q < 1e-2) {
		// 級数 (桁落ちを避ける)
		h = d_complex(kw * (-0.5 * q) * (1 - (q * q / 12)), -kw * (1 - (q * q / 6)));
		w = d_complex((r > 0) ? (kw * kw / (2 * r)) * (1 - (0.25 * q * q)) : 0, -kw * kw * kw / 3 * (1 - (0.1 * q * q)));
	}
	else {
		h = d_complex((cos(q) - 1) / r, -sin(q) / r);
		const d_complex_t t = d_mul(d_complex(1, q), d_complex(cos(q), -sin(q)));
		w = d_rmul(1 / (r * r * r), d_sub(t, d_complex(1, 0)));
	}
	gd[0] = d_sub(gd[0], h);
	gn[0] = d_sub(gn[0], h);
	for (int c = 0; c < 3; c++) {
		gd[1 + c] = d_sub(gd[1 + c], d_rmul(d[c], w));
		gn[1 + c] = d_sub(gn[1 + c], d_rmul(d[c], w));
	}
}

/*
セル対の補正 (t1 / t2 = 電流の向き、NULL なら電荷)。補正は滑らかなので、中心線の上の 2 点ずつの Gauss 求積で足りる
*/
d_complex_t gp_pair(const peec_t *p, const seg_t *s1, const seg_t *s2, const double *t1, const double *t2, double kw)
{
	const int a = p->gpax[p->gppair];
	d_complex_t sum = d_complex(0, 0);
	for (int m = 0; m < (1 << p->ngp); m++) {
		if ((m >> p->gppair) & 1) continue;
		double cd = 1, cn = 0;
		if (t1 != NULL) {
			double tm[3] = {t2[0], t2[1], t2[2]};
			gp_vec(p, m, tm);
			cn = t1[a] * tm[a];
			cd = 0;
			for (int c = 0; c < 3; c++) cd += (c == a) ? 0 : (t1[c] * tm[c]);
		}
		if ((cd == 0) && (cn == 0)) continue;
		const double w = 0.25 * gp_sign(p, m) * s1->len * s2->len;
		for (int q = 0; q < 4; q++) {
			const double g1 = 0.5 + (((q & 1) ? 0.5 : -0.5) / sqrt(3)), g2 = 0.5 + (((q & 2) ? 0.5 : -0.5) / sqrt(3));
			double x[3], y[3];
			for (int c = 0; c < 3; c++) {
				x[c] = s1->x1[c] + (g1 * (s1->x2[c] - s1->x1[c]));
				y[c] = s2->x1[c] + (g2 * (s2->x2[c] - s2->x1[c]));
			}
			d_complex_t gd[4], gn[4];
			gp_corr(p, m, kw, x, y, gd, gn);
			sum = d_add(sum, d_add(d_rmul(w * cd, gd[0]), d_rmul(w * cn, gn[0])));
		}
	}
	return sum;
}
