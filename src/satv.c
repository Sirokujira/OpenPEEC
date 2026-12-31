/*
satv.c

場所ごとの飽和 (satcells = n) : 磁性体を三角柱の要素に分け、要素ごとに違う透磁率で直流の動作点と小信号のインダクタンスを求める

【離散化】 断面の三角形 (mprism は端面の分割、mrod は半径 x 周) を厚さ・軸の方向へ n 層に押し出す。要素の中の磁界は、
発散の無い 4 個の関数 w = (1, 0, 0)、(0, 1, 0)、(0, 0, 1)、(x, y, -2z) (要素の重心が原点。互いに直交) で表す。
5 つの面を通る量がどれも一定で、その和が 0 の組はちょうどこの 4 自由度になる。だから、面を通る磁化をつないで芯の中を 1 周する磁路が厳密に作れ、
μr が大きくても磁路の磁束が抜けない (節点の磁位で表すと、線の界との差が χ 倍に拡大される)。

  要素 : h = N^-1 (g - F^T φ)、 g = ∫ w・H0 dV (H0 = 線の界)、N = ∫ w・w dV (対角)、F = 面を通る w の流束、φ = 面ごとの磁位の平均
  磁化 : m = χs h、 χs = J(H)/(μ0 H)、 H = 要素の |H| の実効値 √(h・Nh/体積)
  面   : 磁荷 q = Σ F m (両側の要素の差し引き) で、φ = V q (V = 面どうしの単層 / (面積 x 面積))

まとめると V^-1 φ - Σ F χs(φ) h(φ) = 0。左辺は Σ 体積 ∫J dH/μ0 + φ・V^-1 φ/2 の勾配で、J が H について単調に増えるので凸。解は 1 つで、
直線探索つきの Newton 法が必ず近づく。Hessian は V^-1 + Σ F E F^T、E = N^-1 D N^-1、
  D = χs N + (χi - χs) (Nh)(Nh)^T/(体積 H²)      (χi = (dJ/dH)/μ0。動作点の H に沿う向きは χi、直交する向きは χs)

【小信号】 同じ Hessian がそのまま動作点での交流の行列になる (直流の鎖交磁束の、離散化した式のままの微分)。μ(f) は曲線の初めの傾きとの比 c を
物体ごとに掛ける : ΔLp = μ0 (Σ c g・E g - b^T A^-1 b)、b = Σ c F E g、A = V^-1 + Σ c F E F^T
*/

#include "peec.h"

#define SV_MAXFACE 5000               // 面の総数の上限 (密行列)
#define SV_MAXIT 100
#define SV_TOL 1e-10

typedef struct {
	int    body, f[5];            // 面 : 側面 3 (辺 k -> k + 1)、下、上
	double cen[3], vol, n[4];     // 重心、体積、N の対角
	double fl[5][4];              // F
	double ex[4][4];              // E
	double h[4];                  // 動作点の H の係数
	double hr;                    // その実効値 [A/m]
} vcell_t;

struct satv_t {
	int    nc, nf, done;
	vcell_t *c;                   // [nc]
	double (*ax)[3][3];           // [nb] 物体の軸
	double *g;                    // [ns x 4 nc]
	double *vi, *a;               // [nf x nf] V^-1、作業域 (実)
	d_complex_t *lp0, *ca;        // [ns x ns] 元の Lp、[nf x nf] 複素の行列 (損失か分散があるとき)
	int    *piv;
	d_complex_t *y;               // [ns x nf] A^-1 b
	d_complex_t *cb;              // [nb] 最後の周波数の c
	double *chi0;                 // [nb] 曲線の初めの傾き
	double *phi;                  // [nf] dcsweep の前の点の解 (次の点の初期値)
};

void satv_free(struct satv_t *m)
{
	if (m == NULL) return;
	free(m->c);
	free(m->ax);
	free(m->g);
	free(m->vi);
	free(m->a);
	free(m->lp0);
	free(m->ca);
	free(m->piv);
	free(m->y);
	free(m->cb);
	free(m->chi0);
	free(m->phi);
	free(m);
}

// 物体の断面の三角形分割 : 原点 o、軸 ax (2 = 押し出しの向き)、厚さ t。0 = 正常
static int body_mesh(const dbody_t *b, pmesh_t *g, double o[3], double ax[3][3], double *t)
{
	memcpy(o, b->c1, 3 * sizeof(double));
	if (b->kind == DBODY_PRISM) {
		memcpy(ax, b->ax, 9 * sizeof(double));
		*t = b->thick;
		return prism_mesh(b, g);
	}
	memset(g, 0, sizeof(pmesh_t));
	double l = 0, *a = ax[2];
	for (int c = 0; c < 3; c++) {
		a[c] = b->c2[c] - b->c1[c];
		l += a[c] * a[c];
	}
	l = sqrt(l);
	for (int c = 0; c < 3; c++) a[c] /= l;
	*t = l;
	const int k0 = (fabs(a[0]) <= fabs(a[1])) ? ((fabs(a[0]) <= fabs(a[2])) ? 0 : 2) : ((fabs(a[1]) <= fabs(a[2])) ? 1 : 2);
	const double s = sqrt(1 - (a[k0] * a[k0]));
	for (int c = 0; c < 3; c++) ax[0][c] = (((c == k0) ? 1 : 0) - (a[k0] * a[c])) / s;
	for (int c = 0; c < 3; c++) ax[1][c] = (a[(c + 1) % 3] * ax[0][(c + 2) % 3]) - (a[(c + 2) % 3] * ax[0][(c + 1) % 3]);

	// 半径 nr x 周 nc。多角形の面積が円と同じになるように半径を広げる
	const int nc = b->n[1], nr = b->n[2], sol = (b->ri <= 0);
	const double da = 2 * PI / nc, k = sqrt(da / sin(da));
	g->np = ((nr + (sol ? 0 : 1)) * nc) + (sol ? 1 : 0);
	g->x = (double *)malloc((size_t)2 * g->np * sizeof(double));
	g->v = (int *)malloc((size_t)6 * nr * nc * sizeof(int));
	if ((g->x == NULL) || (g->v == NULL)) return 1;
	for (int i = sol ? 1 : 0, q = 0; i <= nr; i++) {
		const double r = k * (b->ri + ((b->r - b->ri) * i / nr));
		for (int j = 0; j < nc; j++, q++) {
			g->x[2 * q] = r * cos(j * da);
			g->x[(2 * q) + 1] = r * sin(j * da);
		}
	}
	if (sol) g->x[(2 * g->np) - 2] = g->x[(2 * g->np) - 1] = 0;
	for (int i = 0; i < nr; i++) {
		const int in = (sol ? (i - 1) : i) * nc, ou = in + nc;
		for (int j = 0; j < nc; j++) {
			const int j1 = (j + 1) % nc;
			int *v = &g->v[3 * g->nt];
			if (sol && (i == 0)) {
				v[0] = g->np - 1;
				v[1] = j;
				v[2] = j1;
				g->nt++;
				continue;
			}
			// 対角線の向きは交互にする
			const int e = (i + j) % 2;
			v[0] = in + j;
			v[1] = ou + j;
			v[2] = e ? (in + j1) : (ou + j1);
			v[3] = e ? (ou + j) : (in + j);
			v[4] = ou + j1;
			v[5] = in + j1;
			g->nt += 2;
		}
	}
	return 0;
}

// 点 x と枝 s の距離 (面のセルは半幅だけ近いとみなす)
static double seg_far(const seg_t *s, const double *x)
{
	double d[3], e[3], t = 0, r = 0;
	for (int c = 0; c < 3; c++) {
		d[c] = s->x2[c] - s->x1[c];
		e[c] = x[c] - s->x1[c];
		t += d[c] * e[c];
	}
	t = fmin(1, fmax(0, t / (s->len * s->len)));
	for (int c = 0; c < 3; c++) r += (e[c] - (t * d[c])) * (e[c] - (t * d[c]));
	return sqrt(r) - (0.5 * (s->wid + s->thick));
}

// 要素 k (断面の 3 点 u、局所の原点 o、軸 ax、厚さ dz) の g = ∫ w・H0 dV を全部の枝について
static void cell_load(const peec_t *p, const vcell_t *e, double (*const u)[2], double (*const ax)[3], double dz, double (*const rule)[4], const int *nr, double *g, int st)
{
	static const double gx[3] = {-0.7745966692414834, 0, 0.7745966692414834}, gw[3] = {5.0 / 18, 8.0 / 18, 5.0 / 18};
	double rad = 0;
	for (int k = 0; k < 3; k++) rad = fmax(rad, sqrt((u[k][0] * u[k][0]) + (u[k][1] * u[k][1]) + (0.25 * dz * dz)));
	for (int j = 0; j < p->nseg; j++) {
		double *o = &g[(size_t)j * st];
		for (int k = 0; k < 4; k++) o[k] = 0;
		for (int im = 0; im <= gp_nimg(p); im++) {
			double y[3] = {e->cen[0], e->cen[1], e->cen[2]};
			if (im > 0) gp_pt(p, im, y);           // 鏡像との距離 = 要素の鏡像と枝の距離
			const double d = (seg_far(&p->seg[j], y) - rad) / rad, sg = (im > 0) ? gp_sign(p, im) : 1;
			const int lv = (d > 2) ? 2 : (d > 0.7) ? 3 : 4, nz = 1 << (lv - 2);
			for (int q = 0; q < nr[lv]; q++) {
				const double *r = &rule[(lv * MS_NQ) + q][0];
				double a[2];
				for (int c = 0; c < 2; c++) a[c] = (r[0] * u[0][c]) + (r[1] * u[1][c]) + (r[2] * u[2][c]);
				for (int iz = 0; iz < 3 * nz; iz++) {
					const double z = dz * (((((iz / 3) + 0.5) + (0.5 * gx[iz % 3])) / nz) - 0.5), w = sg * r[3] * gw[iz % 3] / nz * e->vol / (4 * PI);
					double x[3], h[3], l[3];
					for (int c = 0; c < 3; c++) x[c] = e->cen[c] + (a[0] * ax[0][c]) + (a[1] * ax[1][c]) + (z * ax[2][c]);
					branch_field(&p->seg[j], p, im, x, h);
					for (int c = 0; c < 3; c++) {
						l[c] = (h[0] * ax[c][0]) + (h[1] * ax[c][1]) + (h[2] * ax[c][2]);
						o[c] += w * l[c];
					}
					o[3] += w * ((a[0] * l[0]) + (a[1] * l[1]) - (2 * z * l[2]));
				}
			}
		}
	}
}

// 要素と面を作り、V^-1 と g を求める。0 = 正常
int satv_setup(peec_t *p, FILE *fp_log)
{
	const int nb = p->nmbody, ns = p->nseg, nl = p->satn;
	struct satv_t *m = (struct satv_t *)calloc(1, sizeof(struct satv_t));
	pmesh_t *g = (pmesh_t *)calloc((size_t)nb, sizeof(pmesh_t));
	double *th = (double *)malloc((size_t)4 * nb * sizeof(double));
	seg_t *pan = NULL;
	int *adj = NULL, ret = 1, nr[5], i;
	double (*rule)[4] = (double (*)[4])malloc((size_t)5 * MS_NQ * sizeof(*rule));
	double *area = NULL, *yv = NULL, (*uv)[3][2] = NULL;
	p->vsf = m;
	if ((m == NULL) || (g == NULL) || (th == NULL) || (rule == NULL)) goto nomem;
	for (int l = 0; l < 5; l++) nr[l] = tri_quad(l, &rule[l * MS_NQ]);
	m->ax = (double (*)[3][3])malloc((size_t)nb * sizeof(*m->ax));
	if (m->ax == NULL) goto nomem;
	size_t mt = 0;
	double nc = 0, nf = 0;
	for (int o = 0; o < nb; o++) {
		if (p->mbody[o].kind == DBODY_BALL) {
			printf("%s\n", "*** satcells supports mrod and mprism only (no mball)");
			goto done;
		}
		const int er = body_mesh(&p->mbody[o], &g[o], &th[(4 * o) + 1], m->ax[o], &th[4 * o]);
		if (er == 1) goto nomem;
		if (er) {
			printf("*** satcells : body %d could not be divided (use a longer panel length)\n", o + 1);
			goto done;
		}
		if ((size_t)g[o].nt > mt) mt = (size_t)g[o].nt;
		nc += (double)g[o].nt * nl;
		nf += ((double)g[o].nt * (nl + 1)) + (3.0 * g[o].nt * nl);     // 上限 (内側の側面は 2 重に数えている)
	}
	if (nf > 2.5 * SV_MAXFACE) {
		printf("*** satcells : too many cells (%.0f); use a smaller number of layers or coarser divisions\n", nc);
		goto done;
	}
	m->nc = (int)nc;
	m->c = (vcell_t *)calloc((size_t)m->nc, sizeof(vcell_t));
	uv = (double (*)[3][2])malloc((size_t)m->nc * sizeof(*uv));
	pan = (seg_t *)calloc((size_t)nf, sizeof(seg_t));
	area = (double *)malloc((size_t)nf * sizeof(double));
	adj = (int *)malloc(6 * mt * sizeof(int));
	if ((m->c == NULL) || (uv == NULL) || (pan == NULL) || (area == NULL) || (adj == NULL)) goto nomem;
	for (int o = 0, n0 = 0; o < nb; o++) {
		const pmesh_t *e = &g[o];
		const int f0 = m->nf;
		const double dz = th[4 * o] / nl, *c0 = &th[(4 * o) + 1];
		int ne = 0, *id = &adj[3 * mt];
		if (tri_adjacency(e->nt, e->v, adj)) goto nomem;
		for (int k = 0; k < 3 * e->nt; k++) id[k] = ((adj[k] >= 0) && (adj[k] < k)) ? id[adj[k]] : ne++;
		// 面の番号 : 側面 [層 x 辺]、水平の面 [(層 + 1) x 三角形]
		for (int l = 0; l <= nl; l++) {
			for (int k = 0; k < e->nt; k++) {
				const int *v = &e->v[3 * k];
				vcell_t *q = (l < nl) ? &m->c[n0 + (l * e->nt) + k] : NULL;
				double xc[2], a2, r2 = 0;
				const double *x[3] = {&e->x[2 * v[0]], &e->x[2 * v[1]], &e->x[2 * v[2]]};
				for (int c = 0; c < 2; c++) xc[c] = (x[0][c] + x[1][c] + x[2][c]) / 3;
				a2 = ((x[1][0] - x[0][0]) * (x[2][1] - x[0][1])) - ((x[1][1] - x[0][1]) * (x[2][0] - x[0][0]));
				// 水平の面
				seg_t *s = &pan[f0 + (ne * nl) + (l * e->nt) + k];
				s->npv = 3;
				area[f0 + (ne * nl) + (l * e->nt) + k] = 0.5 * a2;
				for (int c = 0; c < 3; c++) {
					for (int t = 0; t < 3; t++) s->pv[(3 * t) + c] = c0[c] + (x[t][0] * m->ax[o][0][c]) + (x[t][1] * m->ax[o][1][c]) + (l * dz * m->ax[o][2][c]);
					s->papex[c] = (s->pv[c] + s->pv[3 + c] + s->pv[6 + c]) / 3;
				}
				if (q == NULL) continue;
				q->body = o;
				q->vol = 0.5 * a2 * dz;
				q->f[3] = f0 + (ne * nl) + (l * e->nt) + k;
				q->f[4] = q->f[3] + e->nt;
				for (int c = 0; c < 3; c++) q->cen[c] = c0[c] + (xc[0] * m->ax[o][0][c]) + (xc[1] * m->ax[o][1][c]) + ((l + 0.5) * dz * m->ax[o][2][c]);
				for (int t = 0; t < 3; t++) {
					const int t1 = (t + 1) % 3, f = f0 + (l * ne) + id[(3 * k) + t];
					const double du = x[t1][0] - x[t][0], dv = x[t1][1] - x[t][1];
					for (int c = 0; c < 2; c++) {
						uv[n0 + (l * e->nt) + k][t][c] = x[t][c] - xc[c];
						r2 += (x[t][c] - xc[c]) * (x[t][c] - xc[c]);
					}
					q->f[t] = f;
					q->fl[t][0] = dv * dz;
					q->fl[t][1] = -du * dz;
					q->fl[t][3] = a2 / 3 * dz;      // 辺の長さ x 重心からの距離 = 2 x 面積 / 3
					area[f] = sqrt((du * du) + (dv * dv)) * dz;
					s = &pan[f];
					s->npv = 4;
					for (int c = 0; c < 3; c++) {
						s->papex[c] = 0;
						for (int z = 0; z < 4; z++) {
							const double *y = ((z == 0) || (z == 3)) ? x[t] : x[t1];
							s->pv[(3 * z) + c] = c0[c] + (y[0] * m->ax[o][0][c]) + (y[1] * m->ax[o][1][c]) + ((l + (z / 2)) * dz * m->ax[o][2][c]);
							s->papex[c] += 0.25 * s->pv[(3 * z) + c];
						}
					}
				}
				q->fl[3][2] = -0.5 * a2;
				q->fl[4][2] = 0.5 * a2;
				q->fl[3][3] = q->fl[4][3] = -0.5 * a2 * dz;
				q->n[0] = q->n[1] = q->n[2] = q->vol;
				q->n[3] = q->vol * ((r2 / 12) + (dz * dz / 3));
			}
		}
		n0 += e->nt * nl;
		m->nf = f0 + (ne * nl) + (e->nt * (nl + 1));
	}
	if (m->nf > SV_MAXFACE) {
		printf("*** satcells : too many faces (%d > %d); use a smaller number of layers or coarser divisions\n", m->nf, SV_MAXFACE);
		goto done;
	}
	const int n = m->nf;
	m->vi = (double *)malloc((size_t)n * n * sizeof(double));
	m->a = (double *)malloc((size_t)n * n * sizeof(double));
	m->g = (double *)malloc((size_t)ns * 4 * m->nc * sizeof(double));
	m->lp0 = (d_complex_t *)malloc((size_t)ns * ns * sizeof(d_complex_t));
	m->y = (d_complex_t *)malloc((size_t)(ns + 1) * n * sizeof(d_complex_t));
	m->cb = (d_complex_t *)malloc((size_t)nb * sizeof(d_complex_t));
	m->chi0 = (double *)malloc((size_t)nb * sizeof(double));
	if ((m->vi == NULL) || (m->a == NULL) || (m->g == NULL) || (m->lp0 == NULL) || (m->y == NULL) || (m->cb == NULL) || (m->chi0 == NULL)) goto nomem;
	memcpy(m->lp0, p->lp, (size_t)ns * ns * sizeof(d_complex_t));

	if (msurf_vmat(p, n, pan, m->a)) goto nomem;
	for (int k = 0; k < n; k++) {
		for (int q = 0; q < n; q++) m->a[((size_t)k * n) + q] /= area[k] * area[q];
	}
	if (dchol(n, m->a)) {
		printf("%s\n", "*** satcells : the matrix is not positive definite (the cells are too thin or too long; change the divisions)");
		goto done;
	}
	// V^-1 = L^-T L^-1。yv の行 k = L^-1 の列 k (k 番目より前は 0)
	yv = (double *)calloc((size_t)n * n, sizeof(double));
	if (yv == NULL) goto nomem;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8)
#endif
	for (i = 0; i < n; i++) {
		double *y = &yv[(size_t)i * n];
		for (int k = i; k < n; k++) {
			const double *l = &m->a[(size_t)k * n];
			y[k] = (((k == i) ? 1 : 0) - ddotn(k - i, &l[i], &y[i])) / l[k];
		}
	}
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8)
#endif
	for (i = 0; i < n; i++) {
		for (int q = 0; q <= i; q++) {
			m->vi[((size_t)i * n) + q] = ddotn(n - i, &yv[((size_t)i * n) + i], &yv[((size_t)q * n) + i]);
		}
	}
	for (int k = 0; k < n; k++) {
		for (int q = 0; q < k; q++) m->vi[((size_t)q * n) + k] = m->vi[((size_t)k * n) + q];
	}
	// 線の界の荷重 : 要素ごとに独立
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4)
#endif
	for (i = 0; i < m->nc; i++) {
		const int o = m->c[i].body;
		cell_load(p, &m->c[i], uv[i], m->ax[o], th[4 * o] / nl, rule, nr, &m->g[4 * i], 4 * m->nc);
	}
	printf("saturation cells = %d, faces = %d\n", m->nc, n);
	fprintf(fp_log, "saturation cells = %d, faces = %d\n", m->nc, n);
	ret = 0;
	goto done;
nomem:
	printf("%s\n", "*** memory allocation error (satcells)");
done:
	for (int o = 0; (g != NULL) && (o < nb); o++) prism_mesh_free(&g[o]);
	free(g);
	free(th);
	free(pan);
	free(adj);
	free(rule);
	free(area);
	free(yv);
	free(uv);
	return ret;
}

// 面の磁位 φ のときの、要素の H の係数 h と実効値
static void cell_h(vcell_t *e, const double *g, const double *phi)
{
	double s = 0;
	for (int k = 0; k < 4; k++) {
		double t = g[k];
		for (int q = 0; q < 5; q++) t -= e->fl[q][k] * phi[e->f[q]];
		e->h[k] = t / e->n[k];
		s += e->n[k] * e->h[k] * e->h[k];
	}
	e->hr = sqrt(s / e->vol);
}

// 物体の曲線 cv (NULL = 一定の chi0) の、H での χs と χi
static void cell_chi(const satc_t *cv, double chi0, double h, double *cs, double *ci)
{
	double dj = chi0 * MU0, j = 0;
	if ((cv != NULL) && (h > 0)) j = sat_j(cv, h, &dj);
	*cs = ((cv != NULL) && (h > 0)) ? j / (MU0 * h) : chi0;
	*ci = dj / MU0;
}

// 要素の E = N^-1 D N^-1
static void cell_e(vcell_t *e, double cs, double ci)
{
	for (int k = 0; k < 4; k++) {
		for (int q = 0; q < 4; q++) e->ex[k][q] = (e->hr > 0) ? (ci - cs) * e->h[k] * e->h[q] / (e->vol * e->hr * e->hr) : 0;
		e->ex[k][k] += cs / e->n[k];
	}
}

// 残差 r = V^-1 φ - Σ F χs h。要素の h も φ のものになる。|r| の大きさの目安を返す
static double residual(struct satv_t *m, const satc_t **cv, const double *g, const double *phi, double *r)
{
	const int n = m->nf;
	double s = 0;
	int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < n; i++) r[i] = ddotn(n, &m->vi[(size_t)i * n], phi);
	for (int k = 0; k < m->nc; k++) {
		vcell_t *e = &m->c[k];
		double cs, ci;
		cell_h(e, &g[4 * k], phi);
		cell_chi(cv[e->body], m->chi0[e->body], e->hr, &cs, &ci);
		for (int q = 0; q < 5; q++) {
			double t = 0;
			for (int l = 0; l < 4; l++) t += e->fl[q][l] * cs * e->h[l];
			r[e->f[q]] -= t;
			s += t * t;
		}
	}
	return s;
}

// a = V^-1 + Σ c F E F^T (実)。cb [物体] = c の実部 (NULL = 1)
static void hessian(struct satv_t *m, const d_complex_t *cb)
{
	const int n = m->nf;
	memcpy(m->a, m->vi, (size_t)n * n * sizeof(double));
	for (int k = 0; k < m->nc; k++) {
		const vcell_t *e = &m->c[k];
		const double c = (cb != NULL) ? cb[e->body].r : 1;
		for (int q = 0; q < 5; q++) {
			double t[4];
			for (int l = 0; l < 4; l++) t[l] = (e->ex[l][0] * e->fl[q][0]) + (e->ex[l][1] * e->fl[q][1]) + (e->ex[l][2] * e->fl[q][2]) + (e->ex[l][3] * e->fl[q][3]);
			for (int s = 0; s < 5; s++) {
				m->a[((size_t)e->f[q] * n) + e->f[s]] += c * ((t[0] * e->fl[s][0]) + (t[1] * e->fl[s][1]) + (t[2] * e->fl[s][2]) + (t[3] * e->fl[s][3]));
			}
		}
	}
}

// L^T x = b (上書き)
static void bsub(int n, const double *l, double *x)
{
	for (int k = n - 1; k >= 0; k--) {
		const double *li = &l[(size_t)k * n];
		x[k] /= li[k];
		for (int q = 0; q < k; q++) x[q] -= li[q] * x[k];
	}
}

// 要素 k の中心の H と B (局所の一定の成分から)、平均の大きさ
static int write_cells(const peec_t *p, const satc_t **cv)
{
	const struct satv_t *m = p->vsf;
	FILE *fp = fopen(FN_SAT, "w");
	if (fp == NULL) {
		printf("*** file %s open error.\n", FN_SAT);
		return 1;
	}
	fprintf(fp, "%s\n", "body,x[m],y[m],z[m],dV[m^3],Bx[T],By[T],Bz[T],absH[A/m],absB[T],mu_secant,mu_incr");
	for (int k = 0; k < m->nc; k++) {
		const vcell_t *e = &m->c[k];
		double cs, ci;
		cell_chi(cv[e->body], m->chi0[e->body], e->hr, &cs, &ci);
		fprintf(fp, "%d,%.9e,%.9e,%.9e,%.9e", e->body + 1, e->cen[0], e->cen[1], e->cen[2], e->vol);
		for (int c = 0; c < 3; c++) {
			double b = 0;
			for (int l = 0; l < 3; l++) b += e->h[l] * m->ax[e->body][l][c];
			fprintf(fp, ",%.9e", MU0 * (1 + cs) * b);
		}
		fprintf(fp, ",%.9e,%.9e,%.9e,%.9e\n", e->hr, MU0 * (1 + cs) * e->hr, 1 + cs, 1 + ci);
	}
	fclose(fp);
	return 0;
}

// 直流の枝の電流 cur の動作点を Newton 法で求める。cv [nb] = 物体の曲線 (NULL = 線形)。0 = 正常
int satv_bias(peec_t *p, const double *cur, const satc_t **cv, double f, FILE *fp_log)
{
	struct satv_t *m = p->vsf;
	const int n = m->nf, nc = m->nc, ns = p->nseg;
	int ret = 1, it, cx = 0;
	double *g = (double *)calloc((size_t)4 * nc, sizeof(double)), *w = (double *)calloc((size_t)4 * n, sizeof(double));
	if ((g == NULL) || (w == NULL)) {
		printf("%s\n", "*** memory allocation error (satcells)");
		goto done;
	}
	double *phi = w, *r = &w[n], *d = &w[2 * n], *x = &w[3 * n];
	for (int o = 0; o < p->nmbody; o++) {
		const dbody_t *b = &p->mbody[o];
		m->chi0[o] = (cv[o] != NULL) ? cv[o]->chi0 : (msurf_mu0(b) - 1);
		cx = cx || (b->mat.tand > 0) || (b->mat.npole > 0) || (b->nt > 0);
	}
	for (int j = 0; j < ns; j++) {
		for (int k = 0; k < 4 * nc; k++) g[k] += cur[j] * m->g[((size_t)j * 4 * nc) + k];
	}
	if ((fp_log == NULL) && (m->phi == NULL)) m->phi = (double *)calloc((size_t)n, sizeof(double));
	const int warm = (fp_log == NULL) && (m->phi != NULL);
	if (warm) memcpy(phi, m->phi, (size_t)n * sizeof(double));
	double ref = residual(m, cv, g, phi, r);
	for (it = 0; it < SV_MAXIT; it++) {
		double e2 = 0, s0 = 0, al = 1, lo = 0, hi = 1;
		for (int k = 0; k < n; k++) e2 += r[k] * r[k];
		if (e2 <= SV_TOL * SV_TOL * ref) break;
		for (int k = 0; k < nc; k++) {
			vcell_t *e = &m->c[k];
			double cs, ci;
			cell_chi(cv[e->body], m->chi0[e->body], e->hr, &cs, &ci);
			cell_e(e, cs, ci);
		}
		hessian(m, NULL);
		if (dchol(n, m->a)) {
			it = SV_MAXIT;
			break;
		}
		for (int k = 0; k < n; k++) d[k] = -r[k];
		dfsub(n, m->a, d);
		bsub(n, m->a, d);
		s0 = -ddotn(n, d, r);
		// 直線探索 : 凸なので、向き d の傾き d・r は α とともに増える。行き過ぎ (正に大きい) なら戻す
		for (int t = 0; t < 40; t++) {
			for (int k = 0; k < n; k++) x[k] = phi[k] + (al * d[k]);
			ref = residual(m, cv, g, x, r);
			const double s = ddotn(n, d, r);
			if (s > 0.5 * s0) hi = al;
			else if ((s < -0.9 * s0) && (t > 0)) lo = al;
			else break;
			al = 0.5 * (lo + hi);
		}
		memcpy(phi, x, (size_t)n * sizeof(double));
	}
	if (it >= SV_MAXIT) {
		printf("*** dcbias : the operating point did not converge (%d iterations)\n", it);
		goto done;
	}
	for (int k = 0; k < nc; k++) {
		vcell_t *e = &m->c[k];
		double cs, ci;
		cell_chi(cv[e->body], m->chi0[e->body], e->hr, &cs, &ci);
		cell_e(e, cs, ci);
	}
	if (warm) memcpy(m->phi, phi, (size_t)n * sizeof(double));
	if (fp_log != NULL) fprintf(fp_log, "=== DC bias of the magnetic bodies (%d iterations, %d cells) ===\n", it, nc);
	if (fp_log != NULL) fprintf(fp_log, "%5s %13s %13s %13s %13s %13s %13s\n", "body", "rms|H|[A/m]", "rms|B|[T]", "max|B|[T]", "mu_initial", "min mu_incr", "max mu_incr");
	for (int o = 0; o < p->nmbody; o++) {
		double v = 0, h2 = 0, b2 = 0, bx = 0, i0 = 1e300, i1 = 0;
		for (int k = 0; k < nc; k++) {
			const vcell_t *e = &m->c[k];
			double cs, ci;
			if (e->body != o) continue;
			cell_chi(cv[o], m->chi0[o], e->hr, &cs, &ci);
			const double b = MU0 * (1 + cs) * e->hr;
			v += e->vol;
			h2 += e->vol * e->hr * e->hr;
			b2 += e->vol * b * b;
			bx = fmax(bx, b);
			i0 = fmin(i0, 1 + ci);
			i1 = fmax(i1, 1 + ci);
		}
		p->mbody[o].hdc = sqrt(h2 / v);
		p->mbody[o].bdc = sqrt(b2 / v);
		if (fp_log != NULL) fprintf(fp_log, "%5d %13.5e %13.5e %13.5e %13.5e %13.5e %13.5e%s\n", o + 1, sqrt(h2 / v), sqrt(b2 / v), bx, 1 + m->chi0[o], i0, i1, (cv[o] == NULL) ? "  (linear)" : "");
	}
	if ((fp_log != NULL) && write_cells(p, cv)) goto done;
	if (cx && (m->ca == NULL)) {
		m->ca = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t));
		m->piv = (int *)malloc((size_t)n * sizeof(int));
		if ((m->ca == NULL) || (m->piv == NULL)) {
			printf("%s\n", "*** memory allocation error (satcells)");
			goto done;
		}
	}
	m->done = 0;
	ret = satv_freq(p, f);
done:
	free(g);
	free(w);
	return ret;
}

// 動作点での小信号 : 周波数 f の p->lp を作る。損失も分散も無ければ 1 回だけ
int satv_freq(peec_t *p, double f)
{
	struct satv_t *m = p->vsf;
	const int n = m->nf, nc = m->nc, ns = p->nseg;
	int j, disp = 0, bad = 0;
	if (m->done) return 0;
	for (int o = 0; o < p->nmbody; o++) {
		m->cb[o] = msurf_mu(&p->mbody[o], f);
		m->cb[o].r -= 1;
		m->cb[o] = d_rmul(1 / m->chi0[o], m->cb[o]);
		disp = disp || (p->mbody[o].mat.npole > 0) || (p->mbody[o].nt > 0);
	}
	double *eg = (double *)malloc((size_t)ns * 4 * nc * sizeof(double)), *re = (double *)malloc((size_t)ns * n * sizeof(double));
	if ((eg == NULL) || (re == NULL)) {
		printf("%s\n", "*** memory allocation error (satcells)");
		free(eg);
		free(re);
		return 1;
	}
	// b = Σ c F E g
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (j = 0; j < ns; j++) {
		const double *g = &m->g[(size_t)j * 4 * nc];
		double *t = &eg[(size_t)j * 4 * nc];
		d_complex_t *y = &m->y[(size_t)j * n];
		for (int k = 0; k < n; k++) y[k] = d_complex(0, 0);
		for (int k = 0; k < nc; k++) {
			const vcell_t *e = &m->c[k];
			for (int l = 0; l < 4; l++) t[(4 * k) + l] = ddotn(4, e->ex[l], &g[4 * k]);
			for (int q = 0; q < 5; q++) y[e->f[q]] = d_add(y[e->f[q]], d_rmul(ddotn(4, e->fl[q], &t[4 * k]), m->cb[e->body]));
		}
	}
	d_complex_t *b = (d_complex_t *)malloc((size_t)ns * n * sizeof(d_complex_t));
	if (b == NULL) {
		printf("%s\n", "*** memory allocation error (satcells)");
		free(eg);
		free(re);
		return 1;
	}
	memcpy(b, m->y, (size_t)ns * n * sizeof(d_complex_t));
	if (m->ca == NULL) {
		hessian(m, m->cb);
		bad = dchol(n, m->a);
	}
	else {
		for (size_t k = 0; k < (size_t)n * n; k++) m->ca[k] = d_complex(m->vi[k], 0);
		for (int k = 0; k < nc; k++) {
			const vcell_t *e = &m->c[k];
			for (int q = 0; q < 5; q++) {
				double t[4];
				for (int l = 0; l < 4; l++) t[l] = ddotn(4, e->ex[l], e->fl[q]);
				for (int s = 0; s < 5; s++) {
					d_complex_t *a = &m->ca[((size_t)e->f[q] * n) + e->f[s]];
					*a = d_add(*a, d_rmul(ddotn(4, t, e->fl[s]), m->cb[e->body]));
				}
			}
		}
		bad = lu_decomp(n, m->ca, m->piv) >= 0;
	}
	if (bad) printf("%s\n", "*** satcells : the matrix is singular");
#ifdef _OPENMP
#pragma omp parallel for if (!bad)
#endif
	for (j = 0; j < ns; j++) {
		d_complex_t *y = &m->y[(size_t)j * n];
		if (bad) continue;
		if (m->ca != NULL) {
			lu_solve(n, m->ca, m->piv, y);
			continue;
		}
		double *x = &re[(size_t)j * n];
		for (int k = 0; k < n; k++) x[k] = y[k].r;
		dfsub(n, m->a, x);
		bsub(n, m->a, x);
		for (int k = 0; k < n; k++) y[k] = d_complex(x[k], 0);
	}
	// ΔLp : 対称なので下三角だけ
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (j = 0; j < ns; j++) {
		for (int q = 0; !bad && (q <= j); q++) {
			d_complex_t s = d_complex(0, 0);
			const double *g = &m->g[(size_t)q * 4 * nc], *t = &eg[(size_t)j * 4 * nc];
			for (int k = 0; k < nc; k++) s = d_add(s, d_rmul(ddotn(4, &g[4 * k], &t[4 * k]), m->cb[m->c[k].body]));
			for (int k = 0; k < n; k++) s = d_sub(s, d_mul(b[((size_t)q * n) + k], m->y[((size_t)j * n) + k]));
			p->lp[((size_t)j * ns) + q] = d_add(m->lp0[((size_t)j * ns) + q], d_rmul(MU0, s));
			p->lp[((size_t)q * ns) + j] = p->lp[((size_t)j * ns) + q];
		}
	}
	m->done = !disp;
	free(eg);
	free(re);
	free(b);
	return bad;
}

// 交流の状態 [7 x 要素] : B/μ0 の 3 成分と、H の係数 4 個
int satv_ncell(const peec_t *p)
{
	return p->vsf->nc;
}

void satv_state(const peec_t *p, const d_complex_t *cur, d_complex_t *x)
{
	const struct satv_t *m = p->vsf;
	int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < m->nc; i++) {
		const vcell_t *e = &m->c[i];
		d_complex_t *o = &x[7 * i], *h = &o[3], b[3];
		for (int k = 0; k < 7; k++) o[k] = d_complex(0, 0);
		for (int j = 0; j < p->nseg; j++) {
			const d_complex_t *y = &m->y[(size_t)j * m->nf];
			for (int k = 0; k < 4; k++) {
				d_complex_t t = d_complex(m->g[(((size_t)j * m->nc) + i) * 4 + k], 0);
				for (int q = 0; q < 5; q++) t = d_sub(t, d_rmul(e->fl[q][k], y[e->f[q]]));
				h[k] = d_add(h[k], d_mul(cur[j], d_rmul(1 / e->n[k], t)));
			}
		}
		// B/μ0 = h + c E N h
		for (int k = 0; k < 3; k++) {
			d_complex_t t = d_complex(0, 0);
			for (int l = 0; l < 4; l++) t = d_add(t, d_rmul(e->ex[k][l] * e->n[l], h[l]));
			b[k] = d_add(h[k], d_mul(m->cb[e->body], t));
		}
		for (int c = 0; c < 3; c++) {
			for (int k = 0; k < 3; k++) o[c] = d_add(o[c], d_rmul(m->ax[e->body][k][c], b[k]));
		}
	}
}

// 要素 k の番号と中心・体積 q [4]、物体の番号を返す
int satv_cell(const peec_t *p, int k, double *q)
{
	const vcell_t *e = &p->vsf->c[k];
	for (int c = 0; c < 3; c++) q[c] = e->cen[c];
	q[3] = e->vol;
	return e->body;
}

// 要素 k の直流の |H| の実効値 [A/m]
double satv_hdc(const peec_t *p, int k)
{
	return p->vsf->c[k].hr;
}

// 要素 k の磁気損失の密度 [W/m^3] : ω μ0 (-Im c)/2 h^H N E N h / 体積。x = 状態の先頭
double satv_loss(const peec_t *p, int k, double f, const d_complex_t *x)
{
	const vcell_t *e = &p->vsf->c[k];
	const d_complex_t *h = &x[(7 * k) + 3];
	double s = 0;
	for (int i = 0; i < 4; i++) {
		for (int j = 0; j < 4; j++) s += e->n[i] * e->ex[i][j] * e->n[j] * ((h[i].r * h[j].r) + (h[i].i * h[j].i));
	}
	return -PI * f * MU0 * msurf_mu(&p->mbody[e->body], f).i / p->vsf->chi0[e->body] * s / e->vol;
}
