/*
dsurf.c

曲面の誘電体 (dball = 球、drod = 円柱・円筒) : 表面の束縛電荷による扱い (準静的)

dielectric (直方体のブリック) は体積の分極電流を枝に持つので、曲面は階段状になる。均質な誘電体では束縛電荷は表面と、
導体に接する所だけにあるので、ここでは表面を平面のパネルに分け、パネルの全電荷 q_i を未知数にする。

  外向き法線の電束の連続   εin (E - σ/2ε0) = εout (E + σ/2ε0)   (E = 主値)

の両辺に面積を掛けると、点電荷がパネルを貫く電束は立体角 Ω で書けるので

  (εin + εout)/2 q_i - (εin - εout) Σ_j Ω_ij/4π q_j = (εin - εout) Σ_c Ω_ic/4π q_c/ε_c

Ω は多角形の閉形式 (三角形ごとの Van Oosterom - Strackee の式) を、電荷の側のセルで平均したもの。閉じた面では Σ_i Ω_ij が
内側の電荷で 4π、面上で 2π、外側で 0 に厳密になるので、束縛電荷の総和 (ガウスの法則) は分割によらず正しい。
導体の自由電荷 q_c は、まわりの媒質の束縛電荷とあわせて q_c/ε_c として見える (ε_c = 導体を囲む媒質)。

q_d を消去すると、導体どうしの電位係数は

  P' = (P_cc + P_cd K) diag(1/ε_c)

になる (相反なので対称。離散化の誤差で崩れる分は平均して対称にする)。損失・分散があれば P' は複素で周波数による。
地板は導体の電荷・束縛電荷とも鏡像 (符号 gp_sign) を足す。

平面波は、右辺の電束に ε0 ∫E_inc·n dS を足す。できた束縛電荷が導体に作る電位 φ を MNA の右辺に入れる (q = C (V - φ))。
近傍界の E は導体の全電荷 q_c/ε_c とパネルの電荷の和。遠方界は物体ごとの束縛電荷の双極子 p の電流 jω p
(波長より十分小さい物体の最低次)。分極電流は回路に入れないので、遅延とは併用できない (input_data.c で拒否する)。
*/

#include "peec.h"

struct dsurf_t {
	int    np;                    // パネルの数
	seg_t  *pan;
	int    *in, *out;             // パネルの内側・外側の物体 (-1 = 空気)
	int    *env;                  // 導体の電荷セルを囲む物体 (-1 = 空気) [nchg]
	double *odd;                  // <Ω>/4π (パネル <- パネル) [np^2]
	double *odc;                  // <Ω>/4π (パネル <- 導体の電荷セル) [np x nchg]
	double *pcd;                  // 1/4πε0 <1/R> (導体の電荷セル - パネル) [nchg x np]
	double *nv;                   // 外向き法線 x 面積 [np x 3]
	d_complex_t *lu, *er;         // 周波数 flu で分解した係数行列と、媒質の比誘電率 (er[0] = 空気)
	int    *piv;
	double flu;
	d_complex_t *ub, *vb;         // 束縛電荷の低ランク項 : 導体のセルの電位 U [ncell x np] と、セルの電荷 -> パネルの電荷 V [np x ncell]
	double fvb;
	d_complex_t *wk;              // dsurf_apply の作業領域 [2 np]
};

static void cross(const double *a, const double *b, double *c)
{
	c[0] = (a[1] * b[2]) - (a[2] * b[1]);
	c[1] = (a[2] * b[0]) - (a[0] * b[2]);
	c[2] = (a[0] * b[1]) - (a[1] * b[0]);
}

static double dot(const double *a, const double *b)
{
	return (a[0] * b[0]) + (a[1] * b[1]) + (a[2] * b[2]);
}

// 材料の複素比誘電率 (mna.c のブリックと共通)
d_complex_t diel_eps(const diel_t *dl, double f)
{
	if (dl->npole <= 0) return d_complex(dl->epsr, -dl->epsr * dl->tand);
	d_complex_t er = d_complex(dl->epsinf, 0);
	for (int k = 0; k < dl->npole; k++) {
		if (dl->pkind[k] == POLE_LORENTZ) {
			const double q = f / dl->pf[k];
			const double r = dl->pg[k] / dl->pf[k];
			er = d_add(er, d_div(d_complex(dl->pde[k], 0),
				d_complex(1 - (q * q), q * r)));
			continue;
		}
		if (dl->pkind[k] == POLE_DRUDE) {
			// -fp^2/(f^2 - j f g) = -(fp/f)^2/(1 - j g/f) (f > 0)
			const double u = dl->pf[k] / f;
			er = d_add(er, d_div(d_complex(-(u * u), 0),
				d_complex(1, -dl->pg[k] / f)));
			continue;
		}
		if (dl->pkind[k] == POLE_SIGMA) {
			er = d_add(er, d_complex(0, -dl->pde[k] / ((2 * PI * f) * EPS0)));
			continue;
		}
		er = d_add(er, d_div(d_complex(dl->pde[k], 0),
			d_complex(1, f / dl->pf[k])));
	}
	return er;
}

// 損失か分散がある (周波数ごとに P' を作り直す)
int dsurf_lossy(const peec_t *p)
{
	for (int b = 0; b < p->ndbody; b++) {
		if ((p->dbody[b].mat.tand > 0) || (p->dbody[b].mat.npole > 0)) return 1;
	}
	return 0;
}

// 点 r から見た多角形パネルの立体角 (外向き法線の側へ抜けるときが正)
static double solid_angle(const seg_t *s, const double *r)
{
	double sum = 0, a[3], b[3], c[3], bc[3];
	for (int i = 0; i < 3; i++) a[i] = s->papex[i] - r[i];
	const double la = sqrt(dot(a, a));
	for (int i = 0; i < 3; i++) b[i] = s->pv[i] - r[i];
	double lb = sqrt(dot(b, b));
	for (int k = 0; k < s->npv; k++) {
		const double *v = &s->pv[3 * ((k + 1) % s->npv)];
		for (int i = 0; i < 3; i++) c[i] = v[i] - r[i];
		const double lc = sqrt(dot(c, c));
		cross(b, c, bc);
		sum += 2 * atan2(dot(a, bc), (la * lb * lc) + (dot(a, b) * lc) + (dot(b, c) * la) + (dot(c, a) * lb));
		memcpy(b, c, sizeof(b));
		lb = lc;
	}
	return sum;
}

static void dbody_center(const dbody_t *b, double *c)
{
	for (int i = 0; i < 3; i++) c[i] = (b->kind == DBODY_BALL) ? b->c1[i] : (0.5 * (b->c1[i] + b->c2[i]));
}

// 物体 b が点 x を含むか
static int body_has(const dbody_t *b, const double *x)
{
	double d[3], t[3];
	for (int i = 0; i < 3; i++) d[i] = x[i] - b->c1[i];
	if (b->kind == DBODY_BALL) return dot(d, d) < b->r * b->r;
	for (int i = 0; i < 3; i++) t[i] = b->c2[i] - b->c1[i];
	const double l2 = dot(t, t), u = dot(d, t) / l2;
	if ((u <= 0) || (u >= 1)) return 0;
	const double r2 = dot(d, d) - (u * u * l2);
	// 中実なら軸上の点の丸め (r2 < 0) で漏らさないよう、内側の条件は円筒のときだけ見る
	return (r2 < b->r * b->r) && ((b->ri <= 0) || (r2 >= b->ri * b->ri));
}

// 点 x を含む最も内側の物体 (skip を除く。-1 = 空気)。入れ子なら内側ほど後の物体に含まれる数が多い
static int body_at(const peec_t *p, const double *x, int skip)
{
	int best = -1;
	double vb = 0;
	for (int b = 0; b < p->ndbody; b++) {
		const dbody_t *e = &p->dbody[b];
		if ((b == skip) || !body_has(e, x)) continue;
		double v = (4.0 / 3) * PI * e->r * e->r * e->r;
		if (e->kind == DBODY_ROD) {
			double t[3];
			for (int i = 0; i < 3; i++) t[i] = e->c2[i] - e->c1[i];
			v = PI * ((e->r * e->r) - (e->ri * e->ri)) * sqrt(dot(t, t));
		}
		if ((best < 0) || (v < vb)) {
			best = b;
			vb = v;
		}
	}
	return best;
}

// 頂点列 (外から見て反時計回り) からパネルを作る
static void add_panel(struct dsurf_t *d, int b, int nv, const double *v)
{
	seg_t *s = &d->pan[d->np];
	memset(s, 0, sizeof(seg_t));
	s->shape = SHAPE_POLY;
	s->npv = nv;
	memcpy(s->pv, v, (size_t)3 * nv * sizeof(double));
	for (int k = 0; k < nv; k++) {
		for (int i = 0; i < 3; i++) s->papex[i] += v[(3 * k) + i] / nv;
	}
	memcpy(s->x1, s->papex, sizeof(s->x1));
	memcpy(s->x2, s->papex, sizeof(s->x2));
	s->len = s->wid = sqrt(poly_area(s));
	s->aP = 0.25 * s->wid;
	d->in[d->np++] = b;
}

// 正二十面体の面を n^2 分割して球面へ写す (20 n^2 枚)。多面体の体積が球と同じになるように膨らませる
static void mesh_ball(struct dsurf_t *d, int ib, const dbody_t *b)
{
	const double g = (1 + sqrt(5)) / 2;
	const double v[12][3] = {{-1, g, 0}, {1, g, 0}, {-1, -g, 0}, {1, -g, 0}, {0, -1, g}, {0, 1, g},
		{0, -1, -g}, {0, 1, -g}, {g, 0, -1}, {g, 0, 1}, {-g, 0, -1}, {-g, 0, 1}};
	static const int fc[20][3] = {{0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
		{11, 10, 2}, {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8}, {3, 8, 9}, {4, 9, 5},
		{2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}};
	const int n = b->n[0], p0 = d->np;
	double vol = 0;
	for (int f = 0; f < 20; f++) {
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < (2 * i) + 1; j++) {
				// 行 i の三角形 j。偶数番は上向き、奇数番は下向き (頂点は面の重心座標の整数)
				const int h = j / 2;
				const int up[3][2] = {{i, h}, {i + 1, h}, {i + 1, h + 1}};
				const int dn[3][2] = {{i, h}, {i + 1, h + 1}, {i, h + 1}};
				double q[9];
				for (int k = 0; k < 3; k++) {
					const int r = (j % 2) ? dn[k][0] : up[k][0], c = (j % 2) ? dn[k][1] : up[k][1];
					double x[3], s = 0;
					for (int m = 0; m < 3; m++) {
						x[m] = ((n - r) * v[fc[f][0]][m]) + ((r - c) * v[fc[f][1]][m]) + (c * v[fc[f][2]][m]);
						s += x[m] * x[m];
					}
					for (int m = 0; m < 3; m++) q[(3 * k) + m] = x[m] / sqrt(s);
				}
				double w[3];
				cross(q, &q[3], w);
				vol += dot(w, &q[6]) / 6;
				add_panel(d, ib, 3, q);
			}
		}
	}
	const double sc = b->r * cbrt((4 * PI / 3) / vol);
	const int np = d->np;
	d->np = p0;
	for (int k = p0; k < np; k++) {
		double q[9];
		for (int i = 0; i < 9; i++) q[i] = b->c1[i % 3] + (sc * d->pan[k].pv[i]);
		add_panel(d, ib, 3, q);
	}
}

// 円柱座標 (半径 r、角 a、高さ z) の頂点を q の k 番目に書く
static void rod_vert(const double *c, const double *t, const double *u, const double *w, double *q, int k, double r, double a, double z)
{
	for (int i = 0; i < 3; i++) q[(3 * k) + i] = c[i] + (z * t[i]) + (r * ((cos(a) * u[i]) + (sin(a) * w[i])));
}

// 円柱・円筒。周を n[1] 等分した角柱で、断面積が円と同じになる半径にする
static void mesh_rod(struct dsurf_t *d, int ib, const dbody_t *b)
{
	const int nz = b->n[0], nf = b->n[1], nr = b->n[2];
	const double af = 2 * PI / nf, sc = sqrt(af / sin(af)), ro = sc * b->r, ri = sc * b->ri;
	double t[3], u[3], w[3], e[3] = {0, 0, 0};
	for (int i = 0; i < 3; i++) t[i] = b->c2[i] - b->c1[i];
	const double l = sqrt(dot(t, t));
	for (int i = 0; i < 3; i++) t[i] /= l;
	int m = 0;
	for (int i = 1; i < 3; i++) {
		if (fabs(t[i]) < fabs(t[m])) m = i;
	}
	e[m] = 1;
	cross(e, t, u);
	const double lu = sqrt(dot(u, u));
	for (int i = 0; i < 3; i++) u[i] /= lu;
	cross(t, u, w);

	for (int j = 0; j < nf; j++) {
		const double a1 = af * j, a2 = af * ((j + 1) % nf);
		double q[12];
		for (int i = 0; i < nz; i++) {
			const double z1 = l * i / nz, z2 = l * (i + 1) / nz;
			rod_vert(b->c1, t, u, w, q, 0, ro, a1, z1);
			rod_vert(b->c1, t, u, w, q, 1, ro, a2, z1);
			rod_vert(b->c1, t, u, w, q, 2, ro, a2, z2);
			rod_vert(b->c1, t, u, w, q, 3, ro, a1, z2);
			add_panel(d, ib, 4, q);
			if (ri <= 0) continue;
			rod_vert(b->c1, t, u, w, q, 0, ri, a1, z1);
			rod_vert(b->c1, t, u, w, q, 1, ri, a1, z2);
			rod_vert(b->c1, t, u, w, q, 2, ri, a2, z2);
			rod_vert(b->c1, t, u, w, q, 3, ri, a2, z1);
			add_panel(d, ib, 4, q);
		}
		for (int i = 0; i < nr; i++) {
			const double r1 = ri + ((ro - ri) * i / nr), r2 = ri + ((ro - ri) * (i + 1) / nr);
			const int nv = (r1 > 0) ? 4 : 3;
			rod_vert(b->c1, t, u, w, q, 0, r2, a1, l);
			rod_vert(b->c1, t, u, w, q, 1, r2, a2, l);
			rod_vert(b->c1, t, u, w, q, 2, r1, a2, l);
			rod_vert(b->c1, t, u, w, q, nv - 1, r1, a1, l);
			add_panel(d, ib, nv, q);
			rod_vert(b->c1, t, u, w, q, 0, r2, a2, 0);
			rod_vert(b->c1, t, u, w, q, 1, r2, a1, 0);
			rod_vert(b->c1, t, u, w, q, 2, r1, a1, 0);
			rod_vert(b->c1, t, u, w, q, nv - 1, r1, a2, 0);
			add_panel(d, ib, nv, q);
		}
	}
}

void dsurf_free(struct dsurf_t *d)
{
	if (d == NULL) return;
	free(d->pan);
	free(d->in);
	free(d->out);
	free(d->env);
	free(d->odd);
	free(d->odc);
	free(d->pcd);
	free(d->nv);
	free(d->lu);
	free(d->ub);
	free(d->vb);
	free(d->wk);
	free(d->er);
	free(d->piv);
	free(d);
}

// 電荷セル s を、パネル全部から見た立体角 / 4π (地板の鏡像込み) の列 o[i * inc] にする。self = 自分のパネル番号 (-1 = 導体)
static void omega_col(const peec_t *p, const struct dsurf_t *d, const seg_t *s, int self, double *px, double *wt, double *o, size_t inc)
{
	const int nq = cell_qpts(s, (self >= 0) ? 1 : 2, 1, px, wt);
	double w = 0;
	for (int q = 0; q < nq; q++) w += wt[q];
	for (int m = 0; m <= gp_nimg(p); m++) {
		const double sg = (m == 0) ? 1 : gp_sign(p, m);
		for (int q = 0; q < nq; q++) {
			double x[3] = {px[3 * q], px[(3 * q) + 1], px[(3 * q) + 2]};
			if (m > 0) gp_pt(p, m, x);
			for (int i = 0; i < d->np; i++) {
				// 平面のパネルは自分自身を貫かない (主値 0)
				if ((m == 0) && (i == self)) continue;
				o[(size_t)i * inc] += sg * wt[q] * solid_angle(&d->pan[i], x) / (4 * PI * w);
			}
		}
	}
}

static int above_planes(const peec_t *p, const double *x)
{
	for (int k = 0; k < p->ngp; k++) {
		if (x[p->gpax[k]] < p->gpc[k] - p->nodetol) return 0;
	}
	for (int k = 0; (p->ngimg > 0) && (k < p->ngo); k++) {
		const double *n = p->gon[k];
		if (dot(n, x) < n[3] - p->nodetol) return 0;
	}
	return 1;
}

// ブリックは物体の外に置く (外にあればブリックの電荷セルは空気中の電荷と同じに扱える)
static int brick_overlap(const peec_t *p, const struct dsurf_t *d)
{
	for (int k = 0; k < p->nseg; k++) {
		const seg_t *s = &p->seg[k];
		if (!s->diel) continue;
		for (int q = 1; q < 4; q++) {
			double x[3];
			for (int c = 0; c < 3; c++) x[c] = s->x1[c] + (0.25 * q * (s->x2[c] - s->x1[c]));
			if (body_at(p, x, -1) >= 0) return 1;
		}
	}
	for (int k = 0; k < p->ndiel; k++) {
		const diel_t *b = &p->diel[k];
		double n[3];
		cross(b->ea, b->eb, n);
		const double nn = sqrt(dot(n, n));
		for (int i = 0; i < d->np; i++) {
			double r[3];
			for (int c = 0; c < 3; c++) r[c] = d->pan[i].papex[c] - b->org[c];
			const double a = dot(r, b->ea) / dot(b->ea, b->ea), e = dot(r, b->eb) / dot(b->eb, b->eb), h = dot(r, n) / (nn * b->thick);
			if ((a > 1e-9) && (a < 1 - 1e-9) && (e > 1e-9) && (e < 1 - 1e-9) && (h > 1e-9) && (h < 1 - 1e-9)) return 1;
		}
	}
	return 0;
}

int dsurf_build(peec_t *p, FILE *fp_log)
{
	struct dsurf_t *d = (struct dsurf_t *)calloc(1, sizeof(struct dsurf_t));
	const int nh = p->nchg;
	size_t mx = 0;
	for (int b = 0; b < p->ndbody; b++) {
		const int *n = p->dbody[b].n;
		mx += (p->dbody[b].kind == DBODY_BALL) ? ((size_t)20 * n[0] * n[0]) : ((size_t)2 * n[1] * (n[0] + n[2]));
	}
	p->dsf = d;
	if (d == NULL) return 1;
	if (mx > DS_MAXPAN) {
		printf("*** dball / drod : too many surface panels (%.0f > %d)\n", (double)mx, DS_MAXPAN);
		return 1;
	}
	d->pan = (seg_t *)malloc(mx * sizeof(seg_t));
	d->in = (int *)malloc(mx * sizeof(int));
	d->out = (int *)malloc(mx * sizeof(int));
	d->env = (int *)malloc((size_t)nh * sizeof(int));
	if ((d->pan == NULL) || (d->in == NULL) || (d->out == NULL) || (d->env == NULL)) return 1;
	for (int b = 0; b < p->ndbody; b++) {
		const dbody_t *e = &p->dbody[b];
		const int k0 = d->np;
		if (e->kind == DBODY_BALL) mesh_ball(d, b, e);
		else mesh_rod(d, b, e);
		for (int k = k0; k < d->np; k++) {
			d->out[k] = body_at(p, d->pan[k].papex, b);
			if (d->out[k] != d->out[k0]) {
				printf("*** dball / drod #%d crosses another dielectric body (nest them or keep them apart)\n", b + 1);
				return 1;
			}
			for (int q = 0; q < d->pan[k].npv; q++) {
				if (above_planes(p, &d->pan[k].pv[3 * q])) continue;
				printf("*** dball / drod #%d is below the ground plane\n", b + 1);
				return 1;
			}
		}
	}
	const int np = d->np;
	if (brick_overlap(p, d)) {
		printf("%s\n", "*** dball / drod overlaps a dielectric brick");
		return 1;
	}
	d->nv = (double *)calloc((size_t)3 * np, sizeof(double));
	if (d->nv == NULL) return 1;
	for (int i = 0; i < np; i++) {
		const seg_t *s = &d->pan[i];
		for (int k = 0; k < s->npv; k++) {
			double u[3];
			cross(&s->pv[3 * k], &s->pv[3 * ((k + 1) % s->npv)], u);
			for (int c = 0; c < 3; c++) d->nv[(3 * i) + c] += 0.5 * u[c];
		}
	}
	for (int h = 0; h < nh; h++) {
		const seg_t *s = &p->chg[h];
		double x[3];
		for (int i = 0; i < 3; i++) x[i] = 0.5 * (s->x1[i] + s->x2[i]);
		d->env[h] = body_at(p, x, -1);
	}
	d->odd = (double *)calloc((size_t)np * np, sizeof(double));
	d->odc = (double *)calloc((size_t)np * nh, sizeof(double));
	d->pcd = (double *)calloc((size_t)nh * np, sizeof(double));
	if ((d->odd == NULL) || (d->odc == NULL) || (d->pcd == NULL)) return 1;
	int j;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (j = 0; j < np + nh; j++) {
		double *px = (double *)malloc((size_t)POLY_NQMAX * 4 * sizeof(double));
		if (j < np) {
			omega_col(p, d, &d->pan[j], j, px, &px[3 * POLY_NQMAX], &d->odd[j], (size_t)np);
			free(px);
			continue;
		}
		const int h = j - np;
		const seg_t *s = &p->chg[h];
		omega_col(p, d, s, -1, px, &px[3 * POLY_NQMAX], &d->odc[h], (size_t)nh);
		free(px);
		for (int i = 0; i < np; i++) {
			const seg_t *t = &d->pan[i];
			double v = neumann_pair_k(s, t, s->aP, t->aP, 0).r;
			for (int m = 1; m <= gp_nimg(p); m++) {
				seg_t m2;
				seg_image(p, t, m, &m2);
				v += gp_sign(p, m) * neumann_pair_k(s, &m2, s->aP, t->aP, 0).r;
			}
			d->pcd[((size_t)h * np) + i] = v / (4 * PI * EPS0 * s->len * t->len);
		}
	}
	int nin = 0;
	for (int h = 0; h < nh; h++) nin += (d->env[h] >= 0);
	printf("dielectric surfaces = %d bodies, %d panels (%d of %d charge cells embedded)\n", p->ndbody, np, nin, nh);
	fprintf(fp_log, "dielectric surfaces = %d bodies, %d panels (%d of %d charge cells embedded)\n", p->ndbody, np, nin, nh);
	return 0;
}

// 係数行列を周波数 f の材料で分解する (無損失なら 1 回だけ)
static int dsurf_factor(const peec_t *p, double f)
{
	struct dsurf_t *d = p->dsf;
	const int np = d->np;
	if ((d->lu != NULL) && (!dsurf_lossy(p) || (d->flu == f))) return 0;
	if (d->lu == NULL) {
		d->lu = (d_complex_t *)malloc((size_t)np * np * sizeof(d_complex_t));
		d->er = (d_complex_t *)malloc((size_t)(p->ndbody + 1) * sizeof(d_complex_t));
		d->piv = (int *)malloc((size_t)np * sizeof(int));
		if ((d->lu == NULL) || (d->er == NULL) || (d->piv == NULL)) return 1;
	}
	d->flu = f;
	d->er[0] = d_complex(1, 0);
	for (int b = 0; b < p->ndbody; b++) d->er[b + 1] = diel_eps(&p->dbody[b].mat, f);
	for (int i = 0; i < np; i++) {
		const d_complex_t ei = d->er[d->in[i] + 1], eo = d->er[d->out[i] + 1], de = d_sub(ei, eo);
		d_complex_t *a = &d->lu[(size_t)i * np];
		for (int j = 0; j < np; j++) a[j] = d_rmul(-d->odd[((size_t)i * np) + j], de);
		a[i] = d_add(a[i], d_rmul(0.5, d_add(ei, eo)));
	}
	if (lu_decomp(np, d->lu, d->piv) >= 0) {
		printf("%s\n", "*** singular dielectric surface matrix");
		return 1;
	}
	return 0;
}

// 電荷セル h の周囲の媒質の 1/ε (pot_entry の重み)
d_complex_t dsurf_invenv(const peec_t *p, int h)
{
	return d_inv(p->dsf->er[p->dsf->env[h] + 1]);
}

/*
電荷を未知数にする経路 (compression = 1 / basis = 1) の電位係数

  P' = P_env + (U V + V^T U^T)/2

P_env は pot_entry() (サブセルの対ごとに (1/ε_g + 1/ε_h)/2 を掛けた真空の値)、
U = P_cd (セル平均)、V = K diag(1/ε_c)。密経路の dsurf_pot() を対称化した行列と同じ式になる。
*/
int dsurf_lowrank(const peec_t *p, double f)
{
	struct dsurf_t *d = p->dsf;
	const int np = d->np, nh = p->nchg, nc = p->ncell;
	if (dsurf_factor(p, f)) return 1;
	if ((d->vb != NULL) && (d->fvb == d->flu)) return 0;
	if (d->vb == NULL) {
		d->ub = (d_complex_t *)calloc((size_t)nc * np, sizeof(d_complex_t));
		d->vb = (d_complex_t *)malloc((size_t)np * nc * sizeof(d_complex_t));
		d->wk = (d_complex_t *)malloc((size_t)2 * np * sizeof(d_complex_t));
		if ((d->ub == NULL) || (d->vb == NULL) || (d->wk == NULL)) return 1;
		for (int h = 0; h < nh; h++) {
			const int c = p->cellof[h];
			for (int i = 0; i < np; i++) d->ub[((size_t)c * np) + i].r += p->chg[h].len / p->carea[c] * d->pcd[((size_t)h * np) + i];
		}
	}
	d->fvb = d->flu;
	d_complex_t *x = (d_complex_t *)malloc((size_t)np * sizeof(d_complex_t));
	if (x == NULL) return 1;
	for (int j = 0; j < nc; j++) {
		for (int i = 0; i < np; i++) x[i] = d_complex(0, 0);
		for (int e = p->csoff[j]; e < p->csoff[j + 1]; e++) {
			const int h = p->csidx[e];
			const d_complex_t w = d_rmul(p->chg[h].len / p->carea[j], dsurf_invenv(p, h));
			for (int i = 0; i < np; i++) x[i] = d_add(x[i], d_rmul(d->odc[((size_t)i * nh) + h], w));
		}
		for (int i = 0; i < np; i++) x[i] = d_mul(x[i], d_sub(d->er[d->in[i] + 1], d->er[d->out[i] + 1]));
		lu_solve(np, d->lu, d->piv, x);
		for (int i = 0; i < np; i++) d->vb[((size_t)i * nc) + j] = x[i];
	}
	free(x);
	return 0;
}

// 低ランク項の要素 (i, j)
d_complex_t dsurf_entry(const peec_t *p, int i, int j)
{
	const struct dsurf_t *d = p->dsf;
	const int np = d->np, nc = p->ncell;
	d_complex_t s = d_complex(0, 0);
	for (int k = 0; k < np; k++) {
		s = d_add(s, d_rmul(d->ub[((size_t)i * np) + k].r, d->vb[((size_t)k * nc) + j]));
		s = d_add(s, d_rmul(d->ub[((size_t)j * np) + k].r, d->vb[((size_t)k * nc) + i]));
	}
	return d_rmul(0.5, s);
}

// 低ランク項と x の積を y に足す (直列 : スレッド数に依らない)
void dsurf_apply(const peec_t *p, const d_complex_t *x, d_complex_t *y)
{
	const struct dsurf_t *d = p->dsf;
	const int np = d->np, nc = p->ncell;
	d_complex_t *u = d->wk, *t = &d->wk[np];
	for (int k = 0; k < 2 * np; k++) u[k] = d_complex(0, 0);
	for (int k = 0; k < np; k++) {
		for (int j = 0; j < nc; j++) u[k] = d_add(u[k], d_mul(d->vb[((size_t)k * nc) + j], x[j]));
	}
	for (int j = 0; j < nc; j++) {
		for (int k = 0; k < np; k++) t[k] = d_add(t[k], d_rmul(d->ub[((size_t)j * np) + k].r, x[j]));
	}
	for (int i = 0; i < nc; i++) {
		d_complex_t s = d_complex(0, 0);
		for (int k = 0; k < np; k++) s = d_add(s, d_rmul(d->ub[((size_t)i * np) + k].r, u[k]));
		y[i] = d_add(y[i], d_rmul(0.5, s));
	}
	for (int k = 0; k < np; k++) {
		for (int i = 0; i < nc; i++) y[i] = d_add(y[i], d_rmul(0.5, d_mul(d->vb[((size_t)k * nc) + i], t[k])));
	}
}

// 平面波の電束 ε0 ∫E·n dS (パネルの重心で評価) を x に足す
static void inc_flux(const struct dsurf_t *d, const pw_wave_t *w, int nw, double kw, d_complex_t *x)
{
	for (int i = 0; i < d->np; i++) {
		for (int k = 0; k < nw; k++) {
			const double ph = kw * dot(w[k].rh, d->pan[i].papex);
			x[i] = d_add(x[i], d_rmul(EPS0 * dot(w[k].ev, &d->nv[3 * i]), d_mul(w[k].e0, d_complex(cos(ph), sin(ph)))));
		}
	}
}

// 束縛電荷 x[nchg + np] : 導体の電荷セルに接する分 q (1/ε - 1) と、表面パネルの電荷。
// q = 容量セルの自由電荷 [ncell] (NULL 可)、w = 平面波 (nw = 0 なら無し)
int dsurf_bound(const peec_t *p, double f, const d_complex_t *q, const pw_wave_t *w, int nw, double kw, d_complex_t *x)
{
	const struct dsurf_t *d = p->dsf;
	const int nh = p->nchg, np = d->np;
	if (dsurf_factor(p, f)) return 1;
	d_complex_t *xp = &x[nh];
	for (int i = 0; i < nh + np; i++) x[i] = d_complex(0, 0);
	for (int h = 0; (q != NULL) && (h < nh); h++) {
		const int c = p->cellof[h];
		const d_complex_t qf = d_rmul(p->chg[h].len / p->carea[c], q[c]);
		const d_complex_t qt = d_mul(qf, d_inv(d->er[d->env[h] + 1]));
		x[h] = d_sub(qt, qf);
		for (int i = 0; i < np; i++) xp[i] = d_add(xp[i], d_rmul(d->odc[((size_t)i * nh) + h], qt));
	}
	if (nw > 0) inc_flux(d, w, nw, kw, xp);
	for (int i = 0; i < np; i++) xp[i] = d_mul(xp[i], d_sub(d->er[d->in[i] + 1], d->er[d->out[i] + 1]));
	lu_solve(np, d->lu, d->piv, xp);
	return 0;
}

// 平面波で分極した誘電体が容量セルに作る平均電位 v[ncell]
int dsurf_vinc(const peec_t *p, double f, const pw_wave_t *w, int nw, double kw, d_complex_t *v)
{
	const struct dsurf_t *d = p->dsf;
	d_complex_t *x = (d_complex_t *)malloc((size_t)(p->nchg + d->np) * sizeof(d_complex_t));
	if ((x == NULL) || dsurf_bound(p, f, NULL, w, nw, kw, x)) {
		free(x);
		return 1;
	}
	for (int c = 0; c < p->ncell; c++) v[c] = d_complex(0, 0);
	for (int h = 0; h < p->nchg; h++) {
		const int c = p->cellof[h];
		d_complex_t s = d_complex(0, 0);
		for (int i = 0; i < d->np; i++) s = d_add(s, d_rmul(d->pcd[((size_t)h * d->np) + i], x[p->nchg + i]));
		v[c] = d_add(v[c], d_rmul(p->chg[h].len / p->carea[c], s));
	}
	free(x);
	return 0;
}

const seg_t *dsurf_panels(const peec_t *p, int *np)
{
	*np = p->dsf->np;
	return p->dsf->pan;
}

// 物体 b を含む最も外側の物体
static int body_root(const peec_t *p, int b)
{
	const struct dsurf_t *d = p->dsf;
	for (int i = 0; i < d->np; i++) {
		if ((d->in[i] == b) && (d->out[i] >= 0)) return body_root(p, d->out[i]);
	}
	return b;
}

// 束縛電荷 x (dsurf_bound) の、外側の物体ごとの双極子モーメント mom[ndbody][3] (入れ子の内側の分は 0)。
// 物体ごとの束縛電荷の和は 0 なので、基準点によらない
void dsurf_dipole(const peec_t *p, const d_complex_t *x, d_complex_t *mom)
{
	const struct dsurf_t *d = p->dsf;
	for (int i = 0; i < 3 * p->ndbody; i++) mom[i] = d_complex(0, 0);
	for (int b = 0; b < p->ndbody; b++) {
		const int r = body_root(p, b);
		double c0[3];
		dbody_center(&p->dbody[r], c0);
		for (int i = 0; i < p->nchg + d->np; i++) {
			const seg_t *s = (i < p->nchg) ? &p->chg[i] : &d->pan[i - p->nchg];
			if (((i < p->nchg) ? d->env[i] : d->in[i - p->nchg]) != b) continue;
			for (int c = 0; c < 3; c++) mom[(3 * r) + c] = d_add(mom[(3 * r) + c], d_rmul((0.5 * (s->x1[c] + s->x2[c])) - c0[c], x[i]));
		}
	}
}

// 放射ベクトルに分極電流 jω p (外側の物体の中心に置く。地板は鏡像) を足す
void dsurf_ff_add(const peec_t *p, const d_complex_t *mom, double omega, double kw, const double rh[3], d_complex_t nv[3])
{
	if ((p->ndbody <= 0) || (mom == NULL)) return;
	for (int b = 0; b < p->ndbody; b++) {
		for (int m = 0; m <= gp_nimg(p); m++) {
			double c0[3];
			dbody_center(&p->dbody[b], c0);
			if (m > 0) gp_pt(p, m, c0);
			const double ph = kw * dot(rh, c0), sg = (m > 0) ? gp_sign(p, m) : 1;
			const d_complex_t e = d_mul(d_complex(0, sg * omega), d_complex(cos(ph), sin(ph)));
			for (int a = 0; a < 3; a++) {
				double u[3] = {0, 0, 0};
				u[a] = 1;
				if (m > 0) gp_vec(p, m, u);
				for (int c = 0; c < 3; c++) nv[c] = d_add(nv[c], d_rmul(u[c], d_mul(e, mom[(3 * b) + a])));
			}
		}
	}
}

/*
電荷セルどうしの幾何二重積分 ig (地板の鏡像込み) から、束縛電荷を消去した P' を作る

容量セル n の全電荷は、電荷セルに長さ相当量の比 w_h = len_h/A_n で配る (pot_fill と同じ)。
*/
int dsurf_pot(const peec_t *p, double f, const d_complex_t *ig, d_complex_t *pmat)
{
	const struct dsurf_t *d = p->dsf;
	const int nh = p->nchg, nc = p->ncell, np = d->np;
	if (dsurf_factor(p, f)) return 1;
	const d_complex_t *a = d->lu, *er = d->er;
	const int *piv = d->piv;
	d_complex_t *x = (d_complex_t *)malloc((size_t)np * sizeof(d_complex_t));
	if (x == NULL) return 1;
	for (int j = 0; j < nc; j++) {
		for (int i = 0; i < np; i++) x[i] = d_complex(0, 0);
		for (int n = 0; n < nc; n++) pmat[((size_t)n * nc) + j] = d_complex(0, 0);
		for (int e = p->csoff[j]; e < p->csoff[j + 1]; e++) {
			const int h = p->csidx[e];
			const d_complex_t w = d_rmul(p->chg[h].len / p->carea[j], d_inv(er[d->env[h] + 1]));
			for (int i = 0; i < np; i++) x[i] = d_add(x[i], d_rmul(d->odc[((size_t)i * nh) + h], w));
			for (int g = 0; g < nh; g++) {
				// ig は長さ相当量の積を含む
				const size_t id = ((size_t)p->cellof[g] * nc) + j;
				pmat[id] = d_add(pmat[id], d_rmul(1 / (4 * PI * EPS0 * p->chg[h].len * p->carea[p->cellof[g]]), d_mul(w, ig[((size_t)g * nh) + h])));
			}
		}
		for (int i = 0; i < np; i++) x[i] = d_mul(x[i], d_sub(er[d->in[i] + 1], er[d->out[i] + 1]));
		lu_solve(np, a, piv, x);
		for (int g = 0; g < nh; g++) {
			d_complex_t v = d_complex(0, 0);
			for (int i = 0; i < np; i++) v = d_add(v, d_rmul(d->pcd[((size_t)g * np) + i], x[i]));
			const size_t id = ((size_t)p->cellof[g] * nc) + j;
			pmat[id] = d_add(pmat[id], d_rmul(p->chg[g].len / p->carea[p->cellof[g]], v));
		}
	}
	for (int i = 0; i < nc; i++) {
		for (int j = 0; j < i; j++) {
			const d_complex_t v = d_rmul(0.5, d_add(pmat[((size_t)i * nc) + j], pmat[((size_t)j * nc) + i]));
			pmat[((size_t)i * nc) + j] = pmat[((size_t)j * nc) + i] = v;
		}
	}
	free(x);
	return 0;
}
