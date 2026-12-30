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
	const dbody_t *body;          // 物体 (誘電体は p->dbody、磁性体は p->mbody) と、その数、メッセージに出すキーの名前
	int    nb;
	const char *key;
	int    nest;                  // 入れ子にできる物体 (メッセージの助言だけに使う)
	int    np;                    // パネルの数
	seg_t  *pan;
	int    *in, *out;             // パネルの内側・外側の物体 (-1 = 空気)
	int    *first;                // 物体の最初のパネル [ndbody + 1]
	int    *parent, *depth;       // 物体をすぐ外で囲む物体 (-1 = 空気) と、入れ子の深さ (0 = 空気に接する)
	int    *poff;                 // 導体の電荷セル h の部分は poff[h] .. poff[h + 1] - 1 [nchg + 1]
	int    *pm;                   // 部分を囲む物体 (-1 = 空気)。セルが面をまたげば部分は 2 個以上になる
	double *pf;                   // 部分の割合 (セルごとの和 = 1)
	double *odd;                  // <Ω>/4π (パネル <- パネル) [np^2]
	double *odc;                  // <Ω>/4π (パネル <- 導体の電荷セルの部分、割合込み) [部分の数 x np]
	double *pcd;                  // 1/4πε0 <1/R> (導体の電荷セル - パネル) [nchg x np]
	double *nv;                   // 外向き法線 x 面積 [np x 3]
	double *pl;                   // 単位法線と、「面の上」とみなす高さ [np x 4]
	d_complex_t *lu, *er;         // 周波数 flu で分解した係数行列と、媒質の比誘電率 (er[0] = 空気)
	int    *piv;
	double flu;
	d_complex_t *ie;              // 電荷セルのまわりの 1/ε の平均 Σ pf/ε [nchg]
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
double solid_angle(const seg_t *s, const double *r)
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

// 大きさ w の面の「上」とみなす高さ : 節点の同一視 (nodetol) と同じだが、w の 1e-4 倍までに抑える
static double surf_tol(const peec_t *p, double w)
{
	return fmax(1e-9 * w, fmin(p->nodetol, 1e-4 * w));
}

// 物体 b が点 x を含むか (表面の上の点は、丸めの向きによらず外とする)
static int body_has(const peec_t *p, const dbody_t *b, const double *x)
{
	const double e = surf_tol(p, b->r);
	double d[3], t[3];
	for (int i = 0; i < 3; i++) d[i] = x[i] - b->c1[i];
	if (b->kind == DBODY_BALL) return sqrt(dot(d, d)) < b->r - e;
	for (int i = 0; i < 3; i++) t[i] = b->c2[i] - b->c1[i];
	const double l2 = dot(t, t), u = dot(d, t) / l2;
	if ((u * sqrt(l2) <= e) || ((1 - u) * sqrt(l2) <= e)) return 0;
	const double r = sqrt(fmax(0, dot(d, d) - (u * u * l2)));
	return (r < b->r - e) && ((b->ri <= 0) || (r > b->ri + e));
}

// 点 x を含む最も内側の物体 (-1 = 空気)
static int body_at(const peec_t *p, const double *x)
{
	const int *dep = p->dsf->depth;
	int best = -1;
	for (int b = 0; b < p->ndbody; b++) {
		if (((best < 0) || (dep[b] > dep[best])) && body_has(p, &p->dbody[b], x)) best = b;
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

// 円柱の軸 t と、それに垂直な u, w (単位ベクトル)。長さを返す
double rod_frame(const dbody_t *b, double *t, double *u, double *w)
{
	double e[3] = {0, 0, 0};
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
	return l;
}

/*
長さ l を n 分割した i 番目の点。grade = 0 なら等間隔

grade = 1 (磁性体) : 縁 (one なら終わりの側だけ、そうでなければ両側) から s の範囲で、間隔を縁からの距離の 1/3 乗で細かくする
(直角の縁の面密度 r^-1/3 に合わせる)。s より内側は等間隔なので、長い棒の中央は粗くならない
*/
double rod_pos(int grade, int i, int n, double l, double s, int one)
{
	if (!grade || (i <= 0) || (i >= n)) return l * i / n;
	const double h = one ? l : (0.5 * l), c = fmin(s, h);
	const int e = one || (2 * i > n);                       // 終わりの縁から測る
	const double x = (one ? 1 : 2) * (h + (0.5 * c)) * (e ? (n - i) : i) / n;       // 縁から数えた (間隔で割った) 長さ
	const double d = (x < 1.5 * c) ? (c * pow(x / (1.5 * c), 1.5)) : (x - (0.5 * c));
	return e ? (l - d) : d;
}

// 円柱・円筒。周を n[1] 等分した角柱で、断面積が円と同じになる半径にする
static void mesh_rod(struct dsurf_t *d, int ib, const dbody_t *b)
{
	const int nz = b->n[0], nf = b->n[1], nr = b->n[2];
	const double af = 2 * PI / nf, sc = sqrt(af / sin(af)), ro = sc * b->r, ri = sc * b->ri;
	double t[3], u[3], w[3];
	const double l = rod_frame(b, t, u, w);

	for (int j = 0; j < nf; j++) {
		const double a1 = af * j, a2 = af * ((j + 1) % nf);
		double q[12];
		for (int i = 0; i < nz; i++) {
			const double z1 = rod_pos(b->grade, i, nz, l, b->r, 0), z2 = rod_pos(b->grade, i + 1, nz, l, b->r, 0);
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
			const double r1 = ri + rod_pos(b->grade, i, nr, ro - ri, b->r, ri <= 0), r2 = ri + rod_pos(b->grade, i + 1, nr, ro - ri, b->r, ri <= 0);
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

// 多角形の押し出し。端面の分割 (境界の点 nb 個、三角形 nt 個) は prism_mesh() のもの
static int prism_nz(const dbody_t *b)
{
	return (int)fmax(2, ceil((b->thick / b->h) - 1e-9));
}

static void mesh_prism(struct dsurf_t *d, int ib, const dbody_t *b, int nb, int nt, const double *x, const int *v)
{
	const int nz = prism_nz(b);
	double q[12];
	for (int i = 0; i < (nb * nz) + (2 * nt); i++) {
		const int side = (i < nb * nz), nv = side ? 4 : 3, f = side ? 0 : (i - (nb * nz));
		for (int k = 0; k < nv; k++) {
			const int e = (k == 1) || (k == 2), top = side ? ((k > 1) ? 1 : 0) : (f % 2);
			// 側面 : 点 i, i + 1 の順で外向き。上の端面は同じ向き、下の端面は逆回り
			const int m = side ? ((i % nb) + e) % nb : v[(3 * (f / 2)) + (top ? k : (2 - k))];
			const double z = side ? rod_pos(1, (i / nb) + top, nz, b->thick, 3 * b->h, 0) : (top ? b->thick : 0);
			for (int c = 0; c < 3; c++) q[(3 * k) + c] = b->c1[c] + (x[2 * m] * b->ax[0][c]) + (x[(2 * m) + 1] * b->ax[1][c]) + (z * b->ax[2][c]);
		}
		add_panel(d, ib, nv, q);
	}
}

void dsurf_free(struct dsurf_t *d)
{
	if (d == NULL) return;
	free(d->pan);
	free(d->in);
	free(d->out);
	free(d->first);
	free(d->parent);
	free(d->depth);
	free(d->pl);
	free(d->poff);
	free(d->pm);
	free(d->pf);
	free(d->ie);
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

// 物体 b の多面体が点 x を含むか
static int mesh_has(const struct dsurf_t *d, int b, const double *x)
{
	double s = 0;
	for (int i = d->first[b]; i < d->first[b + 1]; i++) s += solid_angle(&d->pan[i], x);
	return s > 2 * PI;
}

// パネル i の面に下ろした x の足が、パネルの中 (縁から tl まで) にあるか
static int foot_in(const struct dsurf_t *d, int i, const double *x)
{
	const seg_t *s = &d->pan[i];
	const double *n = &d->pl[4 * i];
	for (int k = 0; k < s->npv; k++) {
		const double *v = &s->pv[3 * k], *w = &s->pv[3 * ((k + 1) % s->npv)];
		double r[3], e[3], c[3];
		for (int q = 0; q < 3; q++) {
			e[q] = w[q] - v[q];
			r[q] = x[q] - v[q];
		}
		cross(e, r, c);
		if (dot(c, n) < -n[3] * sqrt(dot(e, e))) return 0;
	}
	return 1;
}

static double panel_height(const struct dsurf_t *d, int i, const double *x)
{
	double r[3];
	for (int k = 0; k < 3; k++) r[k] = x[k] - d->pan[i].papex[k];
	return dot(&d->pl[4 * i], r);
}

/*
点 x を、物体 c のいちばん近いパネルのすぐ外 (in = 0) / 内 (in = 1) へ移す。動かしたら 1 を返す

面積・体積を合わせた多面体は、角では元の形より外へ、面の中央では内へずれる。その間にある点は、元の形で決まる側へ移す。
周の分割が 5 以下の drod は角柱そのもの (直方体など) として扱い、動かさない
*/
static int to_side(const peec_t *p, const struct dsurf_t *d, int c, int in, double *x)
{
	const dbody_t *e = &p->dbody[c];
	double hb = 0;
	int ib = -1;
	if ((e->kind == DBODY_ROD) && (e->n[1] < 6)) return 0;
	for (int i = d->first[c]; i < d->first[c + 1]; i++) {
		const double h = panel_height(d, i, x);
		if (((ib >= 0) && (fabs(h) >= fabs(hb))) || !foot_in(d, i, x)) continue;
		ib = i;
		hb = h;
	}
	if (ib < 0) return 0;
	const double *n = &d->pl[4 * ib];
	for (int k = 0; k < 3; k++) x[k] += (((in ? -0.5 : 0.5) * n[3]) - hb) * n[k];
	return 1;
}

/*
点 x がパネルの上にあれば、外側へわずかに (surf_tol の半分) ずらす。面の上では立体角が ±2π のどちらにもなり、
符号が丸めで決まってしまう。点を動かすのは 1 回だけで、どのパネルから見ても同じ点なので、閉じた面の和 (0 / 4π) は崩れない。
*/
static void off_surface(const struct dsurf_t *d, double *x)
{
	int n0 = -1, n1 = -1;
	double u[3] = {0, 0, 0}, h0 = 0, h1 = 0, am = 0;
	for (int ps = 0; ps < 2; ps++) {
		for (int i = 0; i < d->np; i++) {
			const double *n = &d->pl[4 * i], h = panel_height(d, i, x), tl = n[3];
			if ((fabs(h) >= tl) || !foot_in(d, i, x)) continue;
			if (ps == 1) {
				am = fmax(am, ((0.5 * tl) - h) / dot(n, u));
				continue;
			}
			for (int k = 0; k < 3; k++) u[k] += n[k];
			if (n0 < 0) {
				n0 = i;
				h0 = h;
			}
			else if (dot(n, &d->pl[4 * n0]) < -0.9) {
				n1 = i;
				h1 = h;
			}
		}
		if (n0 < 0) return;
		if (n1 >= 0) {
			// ごく狭いすき間をはさむ 2 物体の両方に触れている : すき間の中央に置く
			for (int k = 0; k < 3; k++) x[k] += 0.5 * (h1 - h0) * d->pl[(4 * n0) + k];
			return;
		}
		if (ps == 0) {
			const double l = sqrt(dot(u, u));
			for (int k = 0; k < 3; k++) u[k] /= l;
		}
	}
	for (int k = 0; k < 3; k++) x[k] += am * u[k];
}

// 点 x からパネル全部を見た立体角 om [np]。x を含む最も内側の多面体を返す (so [ndbody] は作業領域、self のパネルは除く)
static int omega_pt(const peec_t *p, const struct dsurf_t *d, const double *x, int self, double *om, double *so)
{
	int e = -1;
	for (int b = 0; b < p->ndbody; b++) so[b] = 0;
	for (int i = 0; i < d->np; i++) {
		// 平面のパネルは自分自身を貫かない (主値 0)
		om[i] = (i == self) ? 0 : solid_angle(&d->pan[i], x);
		so[d->in[i]] += om[i];
	}
	for (int b = 0; b < p->ndbody; b++) {
		if ((so[b] > 2 * PI) && ((e < 0) || (d->depth[b] > d->depth[e]))) e = b;
	}
	return e;
}

/*
電荷セル s を、パネル全部から見た立体角 / 4π (地板の鏡像込み) の列にして o に足す。self = 自分のパネル番号 (-1 = 導体)

導体のセルは求積点ごとに囲む媒質 e を決め、媒質ごとの列 o[(e + 1) * np + i] と割合 ew[e + 1] に分ける : 点電荷の束縛分
q (1/ε - 1) と、その点からの電束が、面をまたぐセルでも食い違わない (食い違うとガウスの法則が破れ、分割でも収束しない)。
パネルは o[i * np]。wk [np + ndbody] は作業領域
*/
static void omega_col(const peec_t *p, const struct dsurf_t *d, const seg_t *s, int self, double *px, double *wt, double *wk, double *ew, double *o)
{
	const int nq = cell_qpts(s, (self >= 0) ? 1 : 2, 1, px, wt), np = d->np;
	double w = 0, *om = wk, *so = &wk[np];
	for (int q = 0; q < nq; q++) w += wt[q];
	for (int q = 0; q < nq; q++) {
		double *x = &px[3 * q];
		int e = -1;
		for (int m = 0; m <= gp_nimg(p); m++) {
			const double sg = (m == 0) ? 1 : gp_sign(p, m);
			if ((m == 0) && (self < 0)) {
				const int e0 = body_at(p, x);
				off_surface(d, x);
				e = omega_pt(p, d, x, -1, om, so);
				if (e != e0) {
					// 多面体では e、元の形では e0 の中 : 1 枚だけ違うなら、その面を越えて元の形に合わせる
					int c = e, in = 0;
					while ((c >= 0) && (d->parent[c] != e0)) c = d->parent[c];
					if (c < 0) {
						in = 1;
						for (c = e0; (c >= 0) && (d->parent[c] != e);) c = d->parent[c];
					}
					if ((c >= 0) && to_side(p, d, c, in, x)) e = omega_pt(p, d, x, -1, om, so);
				}
				ew[e + 1] += wt[q] / w;
			}
			else {
				double y[3] = {x[0], x[1], x[2]};
				if (m > 0) {
					gp_pt(p, m, y);
					off_surface(d, y);
				}
				omega_pt(p, d, y, (m == 0) ? self : -1, om, so);
			}
			double *c = (self >= 0) ? &o[self] : &o[(size_t)(e + 1) * np];
			const size_t inc = (self >= 0) ? (size_t)np : 1;
			for (int i = 0; i < np; i++) c[(size_t)i * inc] += sg * wt[q] * om[i] / (4 * PI * w);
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

/*
物体どうし・ブリックとの位置関係は、パネルではなく元の形 (球・円柱・円筒・直方体) で決める (分割によらない)

球の相手は距離の閉形式。円柱どうしは、表面が交わればどちらかの母線 (外面・内面の、軸に平行な線分) が必ず相手に
触れるので、母線と相手の隙間を周方向に最小化する。ブリックとは、母線とブリックの辺で見る。
*/
typedef struct {
	int    box;                   // 1 = 直方体
	double c[3], ax[3][3];        // 円柱 : 軸の始点と (u, w, 軸)、直方体 : 中心と 3 辺の向き
	double h[3];                  // 直方体 : 辺の半分
	double l, r, ri;              // 円柱 : 長さと半径
} shape_t;

static void rod_shape(const dbody_t *b, shape_t *s)
{
	memset(s, 0, sizeof(shape_t));
	memcpy(s->c, b->c1, sizeof(s->c));
	s->l = rod_frame(b, s->ax[2], s->ax[0], s->ax[1]);
	s->r = b->r;
	s->ri = b->ri;
}

static void box_shape(const diel_t *b, shape_t *s)
{
	memset(s, 0, sizeof(shape_t));
	s->box = 1;
	memcpy(s->ax[0], b->ea, sizeof(b->ea));
	memcpy(s->ax[1], b->eb, sizeof(b->eb));
	cross(b->ea, b->eb, s->ax[2]);
	for (int k = 0; k < 3; k++) {
		const double l = sqrt(dot(s->ax[k], s->ax[k]));
		for (int i = 0; i < 3; i++) s->ax[k][i] /= l;
		s->h[k] = 0.5 * ((k < 2) ? l : b->thick);
	}
	for (int i = 0; i < 3; i++) s->c[i] = b->org[i] + (0.5 * (b->ea[i] + b->eb[i])) + (s->h[2] * s->ax[2][i]);
}

static double shape_scale(const shape_t *s)
{
	return sqrt(dot(s->c, s->c)) + s->l + s->r + s->h[0] + s->h[1] + s->h[2];
}

// 形の座標での位置。円柱なら rz = (軸からの距離, 軸方向)
static void shape_rz(const shape_t *s, const double *x, double *rz)
{
	double d[3];
	for (int i = 0; i < 3; i++) d[i] = x[i] - s->c[i];
	const double a = dot(d, s->ax[0]), b = dot(d, s->ax[1]);
	rz[0] = sqrt((a * a) + (b * b));
	rz[1] = dot(d, s->ax[2]);
}

// 線分 a-b 上の位置 t での、形からの隙間 (正 = 外、負 = 中)
static double seg_gap(const shape_t *s, const double *a, const double *b, double t)
{
	double x[3], rz[2], g;
	for (int i = 0; i < 3; i++) x[i] = a[i] + (t * (b[i] - a[i]));
	if (s->box) {
		for (int i = 0; i < 3; i++) x[i] -= s->c[i];
		g = fabs(dot(x, s->ax[0])) - s->h[0];
		g = fmax(g, fabs(dot(x, s->ax[1])) - s->h[1]);
		return fmax(g, fabs(dot(x, s->ax[2])) - s->h[2]);
	}
	shape_rz(s, x, rz);
	g = fmax(rz[0] - s->r, fmax(-rz[1], rz[1] - s->l));
	return (s->ri > 0) ? fmax(g, s->ri - rz[0]) : g;
}

// 線分の隙間。in = 0 : 最小の隙間 (正なら全体が外)、in = 1 : 最小の深さ (正なら全体が中)
static double seg_clear(const shape_t *s, const double *a, const double *b, int in)
{
	double t0 = 0;
	if (!s->box) {
		// 軸に最も近い点。ここで分ければ、それぞれの側で隙間は谷が 1 つの関数になる
		double d[3], v[3];
		for (int i = 0; i < 3; i++) {
			d[i] = a[i] - s->c[i];
			v[i] = b[i] - a[i];
		}
		const double da = dot(d, s->ax[0]), db = dot(d, s->ax[1]), va = dot(v, s->ax[0]), vb = dot(v, s->ax[1]), vv = (va * va) + (vb * vb);
		if (vv > 1e-24 * dot(v, v)) t0 = fmin(1, fmax(0, -((da * va) + (db * vb)) / vv));
	}
	const double g0 = seg_gap(s, a, b, 0), g1 = seg_gap(s, a, b, 1), gm = seg_gap(s, a, b, t0);
	if (in) return -fmax(gm, fmax(g0, g1));
	double g = fmin(gm, fmin(g0, g1));
	const double gr = 0.6180339887498949;
	for (int k = 0; k < 2; k++) {
		double lo = (k == 0) ? 0 : t0, hi = (k == 0) ? t0 : 1;
		if (hi <= lo) continue;
		double x1 = hi - (gr * (hi - lo)), x2 = lo + (gr * (hi - lo)), f1 = seg_gap(s, a, b, x1), f2 = seg_gap(s, a, b, x2);
		for (int it = 0; it < 64; it++) {
			g = fmin(g, fmin(f1, f2));
			if (f1 <= f2) {
				hi = x2;
				x2 = x1;
				f2 = f1;
				x1 = hi - (gr * (hi - lo));
				f1 = seg_gap(s, a, b, x1);
			}
			else {
				lo = x1;
				x1 = x2;
				f1 = f2;
				x2 = lo + (gr * (hi - lo));
				f2 = seg_gap(s, a, b, x2);
			}
		}
	}
	return g;
}

static double gen_clear(const shape_t *rod, double r, double a, const shape_t *s, int in)
{
	double q[6];
	rod_vert(rod->c, rod->ax[2], rod->ax[0], rod->ax[1], q, 0, r, a, 0);
	rod_vert(rod->c, rod->ax[2], rod->ax[0], rod->ax[1], q, 1, r, a, rod->l);
	return seg_clear(s, q, &q[3], in);
}

// 円柱 rod の母線全部についての seg_clear の最小値 (等間隔に見て、谷ごとに黄金分割で詰める)。thr 以下と分かれば打ち切る
#define NGEN 180
static double rod_clear(const shape_t *rod, const shape_t *s, int in, double thr)
{
	double g = 1e300, f[NGEN];
	const double da = 2 * PI / NGEN, gr = 0.6180339887498949;
	for (int k = 0; k < ((rod->ri > 0) ? 2 : 1); k++) {
		const double r = (k == 0) ? rod->r : rod->ri;
		for (int i = 0; i < NGEN; i++) {
			f[i] = gen_clear(rod, r, i * da, s, in);
			g = fmin(g, f[i]);
		}
		for (int i = 0; i < NGEN; i++) {
			const double f1 = f[(i + 1) % NGEN], f0 = f[(i + NGEN - 1) % NGEN];
			if (g <= thr) return g;
			// 点の動き以上に隙間は変わらない。周方向に一定 (同軸) なら丸めの谷を追わない
			if ((f[i] > f1) || (f[i] > f0) || (f[i] - (r * da) > thr) || (fmax(f0, f1) - f[i] < 1e-15 * shape_scale(rod))) continue;
			double lo = (i - 1) * da, hi = (i + 1) * da;
			for (int it = 0; it < 64; it++) {
				const double x1 = hi - (gr * (hi - lo)), x2 = lo + (gr * (hi - lo));
				const double g1 = gen_clear(rod, r, x1, s, in), g2 = gen_clear(rod, r, x2, s, in);
				g = fmin(g, fmin(g1, g2));
				if (g1 <= g2) hi = x2;
				else lo = x1;
			}
		}
	}
	return g;
}

// 軸 d に射影したとき離れていれば、その隙間 (正)。早い棄却用
static double sat_gap(const shape_t *a, const shape_t *b, const double *d)
{
	const double l = sqrt(dot(d, d));
	double g = 0;
	if (l < 1e-9 * (shape_scale(a) + shape_scale(b))) return -1;
	for (int k = 0; k < 2; k++) {
		const shape_t *s = (k == 0) ? a : b;
		const double sg = (k == 0) ? -1 : 1, t = dot(s->ax[2], d) / l;
		double m = dot(s->c, d) / l, e;
		if (s->box) e = (fabs(dot(s->ax[0], d)) * s->h[0] / l) + (fabs(dot(s->ax[1], d)) * s->h[1] / l) + (fabs(t) * s->h[2]);
		else {
			m += 0.5 * s->l * t;
			e = (0.5 * s->l * fabs(t)) + (s->r * sqrt(fmax(0, 1 - (t * t))));
		}
		g += (sg * m) - e;
	}
	return g;
}

// 分離軸が見つかれば 1 (a, b は凸包で見るので、確実に離れている)
static int far_apart(const shape_t *a, const shape_t *b, double tol)
{
	double c[3], n[3];
	for (int i = 0; i < 3; i++) {
		c[i] = b->c[i] - a->c[i];
		if (!a->box) c[i] -= 0.5 * a->l * a->ax[2][i];
		if (!b->box) c[i] += 0.5 * b->l * b->ax[2][i];
	}
	for (int k = 0; k < 4; k++) {
		if (k == 0) memcpy(n, c, sizeof(n));
		else if (k < 3) {
			// 中心を結ぶ線の、片方の軸に垂直な成分
			const double *t = (k == 1) ? a->ax[2] : b->ax[2], ct = dot(c, t);
			for (int i = 0; i < 3; i++) n[i] = c[i] - (ct * t[i]);
		}
		else memcpy(n, a->ax[2], sizeof(n));
		for (int i = 0; (k == 3) && (dot(c, a->ax[2]) < 0) && (i < 3); i++) n[i] = -n[i];
		if (sat_gap(a, b, n) > tol) return 1;
	}
	return 0;
}

// 物体 a, b の関係。0 = 離れている (筒の穴の中も含む)、1 = a が b の中、2 = b が a の中、-1 = 触れるか交差する
static int body_rel(const dbody_t *a, const dbody_t *b)
{
	// 多面体は分割した面がそのまま元の形なので、mesh_cross() だけで決まる
	if ((a->kind == DBODY_PRISM) || (b->kind == DBODY_PRISM)) return 0;
	if ((a->kind == DBODY_BALL) && (b->kind == DBODY_BALL)) {
		double d[3];
		for (int i = 0; i < 3; i++) d[i] = a->c1[i] - b->c1[i];
		const double l = sqrt(dot(d, d)), tol = 1e-13 * (sqrt(dot(a->c1, a->c1)) + a->r + b->r);
		return (l - a->r - b->r > tol) ? 0 : (b->r - a->r - l > tol) ? 1 : (a->r - b->r - l > tol) ? 2 : -1;
	}
	if (a->kind == DBODY_BALL) {
		const int r = body_rel(b, a);
		return (r > 0) ? (3 - r) : r;
	}
	shape_t s, t;
	rod_shape(a, &s);
	if (b->kind == DBODY_BALL) {
		double rz[2];
		shape_rz(&s, b->c1, rz);
		const double tol = 1e-13 * (shape_scale(&s) + b->r), z = rz[1], ro = rz[0];
		// 球の中心から円柱の断面 [ri, r] x [0, l] までの距離
		const double dr = fmax(ro - s.r, (s.ri > 0) ? (s.ri - ro) : (ro - s.r)), dz = fmax(-z, z - s.l);
		if (sqrt((fmax(dr, 0) * fmax(dr, 0)) + (fmax(dz, 0) * fmax(dz, 0))) - b->r > tol) return 0;
		if (-fmax(dr, dz) - b->r > tol) return 2;
		const double zf = fmax(fabs(z), fabs(z - s.l));
		return (b->r - sqrt(((ro + s.r) * (ro + s.r)) + (zf * zf)) > tol) ? 1 : -1;
	}
	rod_shape(b, &t);
	const double tol = 1e-13 * (shape_scale(&s) + shape_scale(&t));
	if (far_apart(&s, &t, tol)) return 0;
	const int oa = rod_clear(&s, &t, 0, tol) > tol, ob = rod_clear(&t, &s, 0, tol) > tol;
	if (oa && ob) return 0;
	if (ob && (rod_clear(&s, &t, 1, tol) > tol)) return 1;
	if (oa && (rod_clear(&t, &s, 1, tol) > tol)) return 2;
	return -1;
}

// 入れ子の親を決める。触れる・交差する・重複する物体は拒否する
static int nest_bodies(struct dsurf_t *d)
{
	const int nb = d->nb;
	for (int b = 0; b < nb; b++) d->depth[b] = 0;
	for (int ps = 0; ps < 2; ps++) {
		for (int b = 0; b < nb; b++) d->parent[b] = -1;
		for (int a = 0; a < nb; a++) {
			for (int b = 0; b < a; b++) {
				const int r = body_rel(&d->body[a], &d->body[b]), in = (r == 1) ? a : b, out = (r == 1) ? b : a;
				if (r < 0) {
					printf("*** %s #%d touches or crosses #%d (%s)\n", d->key, a + 1, b + 1, d->nest ? "nest them or keep them apart" : "keep them apart");
					return 1;
				}
				if (r == 0) continue;
				// 深さ = 含む物体の数。親は含む物体のうち最も深いもの
				if (ps == 0) d->depth[in]++;
				else if ((d->parent[in] < 0) || (d->depth[out] > d->depth[d->parent[in]])) d->parent[in] = out;
			}
		}
	}
	return 0;
}

// パネル s の辺 k がパネル t (単位法線 n) に触れるか : 線分を、面をはさむ薄い板と各辺の内側で切る
static int edge_hit(const seg_t *s, int k, const seg_t *t, const double *n, double tol)
{
	const double *a = &s->pv[3 * k], *b = &s->pv[3 * ((k + 1) % s->npv)];
	double t1 = 0, t2 = 1;
	for (int j = -2; j < t->npv; j++) {
		// f >= 0 の側を残す
		double f[2], m[3];
		const double *v = &t->pv[3 * ((j < 0) ? 0 : j)];
		if (j >= 0) {
			double e[3];
			const double *w = &t->pv[3 * ((j + 1) % t->npv)];
			for (int i = 0; i < 3; i++) e[i] = w[i] - v[i];
			cross(n, e, m);
			const double l = sqrt(dot(m, m));
			for (int i = 0; i < 3; i++) m[i] /= l;
		}
		else {
			for (int i = 0; i < 3; i++) m[i] = (j == -2) ? n[i] : -n[i];
		}
		for (int q = 0; q < 2; q++) {
			const double *x = (q == 0) ? a : b;
			f[q] = (m[0] * (x[0] - v[0])) + (m[1] * (x[1] - v[1])) + (m[2] * (x[2] - v[2])) + tol;
		}
		if ((f[0] < 0) && (f[1] < 0)) return 0;
		if (f[0] < 0) t1 = fmax(t1, f[0] / (f[0] - f[1]));
		if (f[1] < 0) t2 = fmin(t2, f[0] / (f[0] - f[1]));
	}
	return t1 <= t2;
}

// 元の形は離れていても、分割した多面体は表面の近くで食い違う。多面体の関係が元の形と違えば拒否する
static int mesh_cross(const struct dsurf_t *d)
{
	for (int a = 0; a < d->nb; a++) {
		for (int b = 0; b < d->nb; b++) {
			if (a == b) continue;
			// a が b の中にあるべきか
			int c = d->parent[a], bad = 0;
			while ((c >= 0) && (c != b)) c = d->parent[c];
			if (mesh_has(d, b, d->pan[d->first[a]].pv) != (c == b)) bad = 1;
			for (int i = d->first[a]; !bad && (i < d->first[a + 1]); i++) {
				const seg_t *s = &d->pan[i];
				double rs = 0;
				for (int k = 0; k < s->npv; k++) {
					double r[3];
					for (int q = 0; q < 3; q++) r[q] = s->pv[(3 * k) + q] - s->papex[q];
					rs = fmax(rs, sqrt(dot(r, r)));
				}
				for (int j = d->first[b]; !bad && (j < d->first[b + 1]); j++) {
					const seg_t *t = &d->pan[j];
					const double *n = &d->pl[4 * j], tol = 1e-13 * (sqrt(dot(t->papex, t->papex)) + d->body[b].r);
					double r[3];
					for (int q = 0; q < 3; q++) r[q] = s->papex[q] - t->papex[q];
					if (fabs(dot(r, n)) > rs + tol) continue;
					for (int k = 0; !bad && (k < s->npv); k++) bad = edge_hit(s, k, t, n, tol);
				}
			}
			if (bad && ((d->body[a].kind == DBODY_PRISM) || (d->body[b].kind == DBODY_PRISM))) {
				printf("*** %s #%d and #%d touch, cross or contain each other (keep them apart)\n", d->key, a + 1, b + 1);
				return 1;
			}
			if (bad) {
				printf("*** %s #%d and #%d : the meshed surfaces cross (refine or change the divisions%s)\n", d->key, a + 1, b + 1, d->nest ? "; nested bodies fit best with the same ones" : "");
				return 1;
			}
		}
	}
	return 0;
}

// セル s の中立面 (幅のないセルは線分) を q に、その単位法線を n に、面からの厚み (丸線は半径) を ht に入れる
static void cell_face(const seg_t *s, seg_t *q, double *n, double *ht)
{
	double wv[3], w = s->wid;
	*q = *s;
	*ht = 0.5 * s->thick;
	if (s->npv <= 0) {
		memcpy(wv, s->wv, sizeof(wv));
		if ((w <= 0) && (s->shape == SHAPE_ROUND)) *ht = s->radius;
		else if (w <= 0) {
			// 断面を分けない角線 : 幅方向は z x 軸 (軸が z と平行なら x)、wire.c と同じ
			wv[0] = s->x1[1] - s->x2[1];
			wv[1] = s->x2[0] - s->x1[0];
			wv[2] = 0;
			const double l = sqrt(dot(wv, wv));
			for (int i = 0; i < 2; i++) wv[i] = (l < 1e-9 * s->len) ? ((i == 0) ? 1 : 0) : (wv[i] / l);
			w = s->width;
		}
		q->npv = (w > 0) ? 4 : 2;
		for (int i = 0; i < 3; i++) {
			q->pv[i] = s->x1[i] - ((w > 0) ? (0.5 * w * wv[i]) : 0);
			q->pv[3 + i] = s->x2[i] - ((w > 0) ? (0.5 * w * wv[i]) : 0);
			q->pv[6 + i] = s->x2[i] + (0.5 * w * wv[i]);
			q->pv[9 + i] = s->x1[i] + (0.5 * w * wv[i]);
		}
	}
	n[0] = n[1] = n[2] = 0;
	for (int i = 0; i < 3; i++) q->papex[i] = 0;
	for (int k = 0; k < q->npv; k++) {
		double u[3];
		cross(&q->pv[3 * k], &q->pv[3 * ((k + 1) % q->npv)], u);
		for (int i = 0; i < 3; i++) {
			n[i] += u[i];
			q->papex[i] += q->pv[(3 * k) + i] / q->npv;
		}
	}
	const double a = sqrt(dot(n, n));
	for (int i = 0; (a > 0) && (i < 3); i++) n[i] /= a;
}

// 点 x と cell_face() の面 (線分) の距離
static double face_dist(const seg_t *q, const double *n, const double *x)
{
	double g = 1e300, r[3], h = 0;
	int in = (q->npv > 2);
	for (int k = 0; k < ((q->npv > 2) ? q->npv : 1); k++) {
		const double *v = &q->pv[3 * k], *w = &q->pv[3 * ((k + 1) % q->npv)];
		double e[3], c[3];
		for (int i = 0; i < 3; i++) {
			e[i] = w[i] - v[i];
			r[i] = x[i] - v[i];
		}
		const double l2 = dot(e, e), t = (l2 > 0) ? fmin(1, fmax(0, dot(r, e) / l2)) : 0;
		cross(e, r, c);
		if (dot(c, n) < 0) in = 0;
		if (k == 0) h = fabs(dot(r, n));
		for (int i = 0; i < 3; i++) r[i] -= t * e[i];
		g = fmin(g, sqrt(dot(r, r)));
	}
	return in ? h : g;
}

static double face_size(const seg_t *q)
{
	double g = 0;
	for (int k = 0; k < q->npv; k++) {
		double r[3];
		for (int i = 0; i < 3; i++) r[i] = q->pv[(3 * k) + i] - q->papex[i];
		g = fmax(g, sqrt(dot(r, r)));
	}
	return g;
}

/*
導体のセル s が触れる (中にある) 物体の番号 (-1 = 無し)。元の形と、分割した多面体の両方で見る

near : 面の近くにセルがあり、パネルが粗ければ 1 にする (パネルの重心からセルの中心線・中立面までの距離が、パネルの最も長い辺の DS_NEAR 倍未満)。
skip (>= 0) の物体は見ない (物体どうしの近さを、パネルをセルとして調べるため)
*/
#define DS_NEAR 0.75
int surf_touch(const struct dsurf_t *d, const seg_t *s, int skip, int *near)
{
	seg_t q;
	double n[3], ht;
	cell_face(s, &q, n, &ht);
	const double rq = face_size(&q);
	for (int b = 0; b < d->nb; b++) {
		const dbody_t *e = &d->body[b];
		if (b == skip) continue;
		if (e->kind == DBODY_BALL) {
			if (face_dist(&q, n, e->c1) <= (e->r + ht) * (1 + 1e-9)) return b;
		}
		else if (e->kind == DBODY_PRISM) {
			// 面との接触は下で調べるので、全体が中にある場合だけ
			if (mesh_has(d, b, q.pv)) return b;
		}
		else {
			shape_t t;
			rod_shape(e, &t);
			if (seg_clear(&t, s->x1, s->x2, 0) <= ht + (1e-9 * shape_scale(&t))) return b;
		}
		for (int i = d->first[b]; i < d->first[b + 1]; i++) {
			const seg_t *t = &d->pan[i];
			const double *m = &d->pl[4 * i];
			double r[3], el = 0;
			for (int k = 0; k < 3; k++) r[k] = t->papex[k] - q.papex[k];
			for (int k = 0; k < t->npv; k++) {
				double u[3];
				for (int c = 0; c < 3; c++) u[c] = t->pv[(3 * ((k + 1) % t->npv)) + c] - t->pv[(3 * k) + c];
				el = fmax(el, sqrt(dot(u, u)));
			}
			if (sqrt(dot(r, r)) > rq + el + (2 * ht)) continue;       // パネルの重心から頂点までは el より短い
			if (face_dist(&q, n, t->papex) < DS_NEAR * el) *near = 1;
			const double tol = ht + (1e-12 * (rq + el));
			for (int k = 0; k < ((q.npv > 2) ? q.npv : 1); k++) {
				if (edge_hit(&q, k, t, m, tol)) return b;
			}
			for (int k = 0; (q.npv > 2) && (k < t->npv); k++) {
				if (edge_hit(t, k, &q, n, tol)) return b;
			}
		}
	}
	return -1;
}

// ブリックは物体 (誘電体・磁性体) の外に置く (外にあればブリックのセルは空気中の電荷・電流と同じに扱える)。接するのはよい。重なる物体の番号 (-1 = 無し)
int brick_overlap(const peec_t *p, const dbody_t *body, int nb)
{
	for (int k = 0; k < p->ndiel; k++) {
		shape_t s, t;
		box_shape(&p->diel[k], &s);
		for (int b = 0; b < nb; b++) {
			const dbody_t *e = &body[b];
			if (e->kind == DBODY_PRISM) continue;        // brick_in_prism() が分割した面で調べる
			if (e->kind == DBODY_BALL) {
				double d2 = 0;
				for (int i = 0; i < 3; i++) {
					double r[3];
					for (int c = 0; c < 3; c++) r[c] = e->c1[c] - s.c[c];
					const double g = fmax(0, fabs(dot(r, s.ax[i])) - s.h[i]);
					d2 += g * g;
				}
				if (sqrt(d2) < e->r - (1e-9 * (e->r + shape_scale(&s)))) return b;
				continue;
			}
			rod_shape(e, &t);
			const double tol = 1e-9 * (shape_scale(&s) + shape_scale(&t));
			if (far_apart(&t, &s, -tol)) continue;
			// 辺 12 本と、面がちょうど重なる配置のための中心線 3 本
			for (int a = 0; a < 3; a++) {
				for (int c = 0; c < 5; c++) {
					double x[6];
					const double u = (c == 4) ? 0 : ((c & 1) ? 1 : -1), v = (c == 4) ? 0 : ((c & 2) ? 1 : -1);
					for (int i = 0; i < 6; i++) {
						x[i] = s.c[i % 3] + (((i < 3) ? -1 : 1) * s.h[a] * s.ax[a][i % 3])
						     + (u * s.h[(a + 1) % 3] * s.ax[(a + 1) % 3][i % 3]) + (v * s.h[(a + 2) % 3] * s.ax[(a + 2) % 3][i % 3]);
					}
					if (seg_clear(&t, x, &x[3], 0) < -tol) return b;
				}
			}
			if (rod_clear(&t, &s, 0, -tol * 1.001) < -tol) return b;
			double y[6];
			for (int i = 0; i < 6; i++) y[i] = (i < 3) ? e->c1[i] : e->c2[i - 3];
			if ((e->ri <= 0) && (seg_clear(&s, y, &y[3], 0) < -tol)) return b;
		}
	}
	return -1;
}

// 多角形の押し出しと重なる誘電体ブリックがあれば、その物体の番号 (-1 = 無し)。どちらも多面体なので、わずかに縮めたブリックとの交差で決める
int brick_in_prism(const peec_t *p, const struct dsurf_t *d)
{
	for (int k = 0; k < p->ndiel; k++) {
		shape_t s;
		seg_t q[6];
		double n[6][3], sc;
		box_shape(&p->diel[k], &s);
		sc = shape_scale(&s);
		for (int f = 0; f < 6; f++) {
			const int a = f / 2, a1 = (a + 1) % 3, a2 = (a + 2) % 3;
			const double sg = (f % 2) ? 1 : -1;
			memset(&q[f], 0, sizeof(seg_t));
			q[f].npv = 4;
			for (int i = 0; i < 3; i++) n[f][i] = sg * s.ax[a][i];
			for (int m = 0; m < 4; m++) {
				const double u = ((m == 1) || (m == 2)) ? 1 : -1, v = sg * ((m > 1) ? 1 : -1);
				for (int i = 0; i < 3; i++) {
					q[f].pv[(3 * m) + i] = s.c[i] + (sg * (s.h[a] - (1e-9 * sc)) * s.ax[a][i]) + (u * (s.h[a1] - (1e-9 * sc)) * s.ax[a1][i])
					                     + (v * (s.h[a2] - (1e-9 * sc)) * s.ax[a2][i]);
				}
			}
		}
		for (int b = 0; b < d->nb; b++) {
			if (d->body[b].kind != DBODY_PRISM) continue;
			if (mesh_has(d, b, s.c)) return b;
			for (int i = d->first[b]; i < d->first[b + 1]; i++) {
				const seg_t *t = &d->pan[i];
				for (int f = 0; f < 6; f++) {
					for (int m = 0; m < 4; m++) {
						if (edge_hit(&q[f], m, t, &d->pl[4 * i], 0)) return b;
					}
					for (int m = 0; m < t->npv; m++) {
						if (edge_hit(t, m, &q[f], n[f], 0)) return b;
					}
				}
				// ブリックが物体の全体を含む
				double r[3], g = -1e300;
				for (int c = 0; c < 3; c++) r[c] = t->pv[c] - s.c[c];
				for (int c = 0; c < 3; c++) g = fmax(g, fabs(dot(r, s.ax[c])) - s.h[c] + (1e-9 * sc));
				if (g < 0) return b;
			}
		}
	}
	return -1;
}

// 物体 nb 個の表面を分割する (dsurf.c と msurf.c で共通)。位置関係・多面体の交差も調べ、使えなければ理由を表示して NULL を返す
struct dsurf_t *surf_mesh(const peec_t *p, const dbody_t *body, int nb, const char *key)
{
	struct dsurf_t *d = (struct dsurf_t *)calloc(1, sizeof(struct dsurf_t));
	size_t mx = 0;
	int *pn = (int *)calloc((size_t)2 * nb, sizeof(int)), **pv = (int **)calloc((size_t)nb, sizeof(int *));      // 押し出しの端面の分割
	double **px = (double **)calloc((size_t)nb, sizeof(double *));
	if ((pn == NULL) || (pv == NULL) || (px == NULL)) goto fail;
	for (int b = 0; b < nb; b++) {
		const int *n = body[b].n;
		if (body[b].kind == DBODY_PRISM) {
			static const char *const why[4] = {"", "malloc", "too many panels (use a longer edge length)", "the outline cannot be divided into triangles"};
			const int er = (body[b].thick / body[b].h > DS_MAXPAN) ? 2 : prism_mesh(&body[b], &pn[2 * b], &pn[(2 * b) + 1], &px[b], &pv[b]);
			if (er) {
				printf("*** %s #%d : %s\n", key, b + 1, why[er]);
				goto fail;
			}
			mx += ((size_t)pn[2 * b] * prism_nz(&body[b])) + ((size_t)2 * pn[(2 * b) + 1]);
			continue;
		}
		mx += (body[b].kind == DBODY_BALL) ? ((size_t)20 * n[0] * n[0]) : ((size_t)2 * n[1] * (n[0] + n[2]));
	}
	if (d == NULL) goto fail;
	d->body = body;
	d->nb = nb;
	d->key = key;
	d->nest = (body == p->dbody);
	if (mx > DS_MAXPAN) {
		printf("*** %s : too many surface panels (%.0f > %d)\n", key, (double)mx, DS_MAXPAN);
		goto fail;
	}
	d->pan = (seg_t *)malloc(mx * sizeof(seg_t));
	d->in = (int *)malloc(mx * sizeof(int));
	d->out = (int *)malloc(mx * sizeof(int));
	d->first = (int *)malloc((size_t)(nb + 1) * sizeof(int));
	d->parent = (int *)malloc((size_t)nb * sizeof(int));
	d->depth = (int *)malloc((size_t)nb * sizeof(int));
	d->nv = (double *)calloc((size_t)3 * mx, sizeof(double));
	d->pl = (double *)malloc((size_t)4 * mx * sizeof(double));
	if ((d->pan == NULL) || (d->in == NULL) || (d->out == NULL) || (d->first == NULL) || (d->parent == NULL)
	 || (d->depth == NULL) || (d->nv == NULL) || (d->pl == NULL)) {
		printf("*** %s : malloc\n", key);
		goto fail;
	}
	if (nest_bodies(d)) goto fail;
	for (int b = 0; b < nb; b++) {
		d->first[b] = d->np;
		if (body[b].kind == DBODY_BALL) mesh_ball(d, b, &body[b]);
		else if (body[b].kind == DBODY_PRISM) mesh_prism(d, b, &body[b], pn[2 * b], pn[(2 * b) + 1], px[b], pv[b]);
		else mesh_rod(d, b, &body[b]);
		for (int k = d->first[b]; k < d->np; k++) d->out[k] = d->parent[b];
	}
	d->first[nb] = d->np;
	for (int i = 0; i < d->np; i++) {
		const seg_t *s = &d->pan[i];
		for (int k = 0; k < s->npv; k++) {
			double u[3];
			cross(&s->pv[3 * k], &s->pv[3 * ((k + 1) % s->npv)], u);
			for (int c = 0; c < 3; c++) d->nv[(3 * i) + c] += 0.5 * u[c];
		}
		const double a = sqrt(dot(&d->nv[3 * i], &d->nv[3 * i]));
		for (int c = 0; c < 3; c++) d->pl[(4 * i) + c] = d->nv[(3 * i) + c] / a;
		d->pl[(4 * i) + 3] = surf_tol(p, s->wid) + (4e-15 * sqrt(dot(s->papex, s->papex)));
	}
	if (!mesh_cross(d)) goto done;
fail:
	dsurf_free(d);
	d = NULL;
done:
	for (int b = 0; b < nb; b++) {
		if (pv != NULL) free(pv[b]);
		if (px != NULL) free(px[b]);
	}
	free(pn);
	free(pv);
	free(px);
	return d;
}

// surf_mesh() の表面パネル (物体 b の分は first[b] .. first[b + 1] - 1)
const seg_t *surf_panels(const struct dsurf_t *d, const int **first)
{
	*first = d->first;
	return d->pan;
}

int surf_nested(const struct dsurf_t *d)
{
	for (int b = 0; b < d->nb; b++) {
		if (d->parent[b] >= 0) return 1;
	}
	return 0;
}

int dsurf_build(peec_t *p, FILE *fp_log)
{
	const int nh = p->nchg;
	struct dsurf_t *d = surf_mesh(p, p->dbody, p->ndbody, "dball / drod");
	p->dsf = d;
	if (d == NULL) return 1;
	const int np = d->np;
	if (brick_overlap(p, p->dbody, p->ndbody) >= 0) {
		printf("%s\n", "*** dball / drod overlaps a dielectric brick");
		return 1;
	}
	for (int k = 0; k < np; k++) {
		for (int q = 0; q < d->pan[k].npv; q++) {
			if (above_planes(p, &d->pan[k].pv[3 * q])) continue;
			printf("*** dball / drod #%d is below the ground plane\n", d->in[k] + 1);
			return 1;
		}
	}
	d->poff = (int *)calloc((size_t)nh + 1, sizeof(int));
	d->ie = (d_complex_t *)malloc((size_t)nh * sizeof(d_complex_t));
	if ((d->poff == NULL) || (d->ie == NULL)) return 1;
	d->odd = (double *)calloc((size_t)np * np, sizeof(double));
	const int nm = p->ndbody + 1;
	double **col = (double **)calloc((size_t)nh, sizeof(double *));      // セルごとの (割合 [nm]、列 [nm x np])
	d->pcd = (double *)calloc((size_t)nh * np, sizeof(double));
	if ((d->odd == NULL) || (col == NULL) || (d->pcd == NULL)) {
		free(col);
		return 1;
	}
	int j;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (j = 0; j < np + nh; j++) {
		double *px = (double *)malloc((((size_t)POLY_NQMAX * 4) + np + p->ndbody) * sizeof(double));
		double *wk = (px == NULL) ? NULL : &px[4 * POLY_NQMAX];
		if (j < np) {
			if (px == NULL) d->odd[j] = NAN;
			else omega_col(p, d, &d->pan[j], j, px, &px[3 * POLY_NQMAX], wk, NULL, d->odd);
			free(px);
			continue;
		}
		const int h = j - np;
		const seg_t *s = &p->chg[h];
		double *cb = (px == NULL) ? NULL : (double *)calloc((size_t)nm * (np + 1), sizeof(double));
		if (cb != NULL) {
			omega_col(p, d, s, -1, px, &px[3 * POLY_NQMAX], wk, cb, &cb[nm]);
			// 使った媒質だけを残す
			int k = 0;
			for (int b = 0; b < nm; b++) {
				if (cb[b] <= 0) continue;
				memmove(&cb[nm + ((size_t)k * np)], &cb[nm + ((size_t)b * np)], (size_t)np * sizeof(double));
				k++;
			}
			d->poff[h + 1] = k;
			double *c2 = (double *)realloc(cb, (nm + ((size_t)k * np)) * sizeof(double));
			col[h] = (c2 != NULL) ? c2 : cb;
		}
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
	int nin = 0, bad = 0;
	for (int i = 0; i < np; i++) bad |= isnan(d->odd[i]);
	for (int h = 0; h < nh; h++) {
		bad |= (col[h] == NULL);
		d->poff[h + 1] += d->poff[h];
	}
	d->pm = (int *)malloc((size_t)d->poff[nh] * sizeof(int));
	d->pf = (double *)malloc((size_t)d->poff[nh] * sizeof(double));
	d->odc = (double *)malloc((size_t)d->poff[nh] * np * sizeof(double));
	bad |= (d->pm == NULL) || (d->pf == NULL) || (d->odc == NULL);
	for (int h = 0; h < nh; h++) {
		int k = d->poff[h];
		for (int b = 0; !bad && (b < nm); b++) {
			if (col[h][b] <= 0) continue;
			d->pm[k] = b - 1;
			d->pf[k++] = col[h][b];
		}
		if (!bad) {
			memcpy(&d->odc[(size_t)d->poff[h] * np], &col[h][nm], (size_t)(k - d->poff[h]) * np * sizeof(double));
			nin += (col[h][0] < 0.5);
		}
		free(col[h]);
	}
	free(col);
	if (bad) {
		printf("%s\n", "*** dball / drod : malloc");
		return 1;
	}
	printf("dielectric surfaces = %d bodies, %d panels (%d of %d charge cells embedded)\n", p->ndbody, np, nin, nh);
	fprintf(fp_log, "dielectric surfaces = %d bodies, %d panels (%d of %d charge cells embedded)\n", p->ndbody, np, nin, nh);
	return 0;
}

// 電荷セル h の自由電荷 q が、束縛分 (1/ε) 込みでパネルに作る電束 (ε0 倍) を x [np] に足す
static void add_flux(const struct dsurf_t *d, int h, d_complex_t q, d_complex_t *x)
{
	for (int k = d->poff[h]; k < d->poff[h + 1]; k++) {
		const d_complex_t w = d_mul(q, d_inv(d->er[d->pm[k] + 1]));
		const double *o = &d->odc[(size_t)k * d->np];
		for (int i = 0; i < d->np; i++) x[i] = d_add(x[i], d_rmul(o[i], w));
	}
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
	for (int h = 0; h < p->nchg; h++) {
		d->ie[h] = d_complex(0, 0);
		for (int k = d->poff[h]; k < d->poff[h + 1]; k++) d->ie[h] = d_add(d->ie[h], d_rmul(d->pf[k], d_inv(d->er[d->pm[k] + 1])));
	}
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

// 電荷セル h の周囲の媒質の 1/ε の平均 (pot_entry の重み)
d_complex_t dsurf_invenv(const peec_t *p, int h)
{
	return p->dsf->ie[h];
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
			add_flux(d, h, d_complex(p->chg[h].len / p->carea[j], 0), x);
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
		x[h] = d_sub(d_mul(qf, d->ie[h]), qf);
		add_flux(d, h, qf, xp);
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

// 物体 b を含む最も外側の物体 (親は必ず深さが 1 小さいので終わる)
static int body_root(const peec_t *p, int b)
{
	while (p->dsf->parent[b] >= 0) b = p->dsf->parent[b];
	return b;
}

// 束縛電荷 x (dsurf_bound) の、外側の物体ごとの双極子モーメント mom[ndbody][3] (入れ子の内側の分は 0)。
// 物体ごとの束縛電荷の和は 0 なので、基準点によらない
void dsurf_dipole(const peec_t *p, const d_complex_t *x, d_complex_t *mom)
{
	const struct dsurf_t *d = p->dsf;
	for (int i = 0; i < 3 * p->ndbody; i++) mom[i] = d_complex(0, 0);
	for (int i = 0; i < p->nchg + d->np; i++) {
		const int h = (i < p->nchg) ? i : -1;
		const seg_t *s = (h >= 0) ? &p->chg[h] : &d->pan[i - p->nchg];
		// 導体のセルの束縛電荷は、割合 pf (1/ε - 1) で物体に分ける (パネルは丸ごと)
		const d_complex_t dn = (h >= 0) ? d_sub(d->ie[h], d_complex(1, 0)) : d_complex(1, 0);
		if (d_abs(dn) <= 0) continue;
		for (int k = (h >= 0) ? d->poff[h] : 0; k < ((h >= 0) ? d->poff[h + 1] : 1); k++) {
			const int b = (h >= 0) ? d->pm[k] : d->in[i - p->nchg];
			if (b < 0) continue;
			const int r = body_root(p, b);
			double c0[3];
			dbody_center(&p->dbody[r], c0);
			d_complex_t q = x[i];
			if (h >= 0) q = d_mul(q, d_div(d_rmul(d->pf[k], d_sub(d_inv(d->er[b + 1]), d_complex(1, 0))), dn));
			for (int c = 0; c < 3; c++) mom[(3 * r) + c] = d_add(mom[(3 * r) + c], d_rmul((0.5 * (s->x1[c] + s->x2[c])) - c0[c], q));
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
			const d_complex_t w = d_rmul(p->chg[h].len / p->carea[j], d->ie[h]);
			add_flux(d, h, d_complex(p->chg[h].len / p->carea[j], 0), x);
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
