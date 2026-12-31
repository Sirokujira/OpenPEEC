/*
prism.c

多角形を押し出した磁性体 (mprism) の外形と、その端面の三角形分割

- 輪郭 (mpath) は面内の座標 (u, v) の折れ線と円弧。閉じた単純な多角形の外形と、その中の窓 (穴)。向きはどちらでもよい (外形を反時計回り、窓を時計回りにそろえる)
- 辺は目標の長さ h で分け、角 (折れ角 20 度以上) に近い側を細かくする (rod_pos と同じ規則)。側面と両端面は同じ点を使うので、面は必ず閉じる
- 端面 : 窓を最も近い見える角どうしの橋で外形につなぎ、角だけの多角形を耳切りで三角形に分け、辺の点を境界の辺の上に入れ、中の点 (境界の内側の 1 列と六角格子) を加える。
  点を入れるたびに、対角線の入れ替えで Delaunay 分割に直す。境界の辺は隣が無いので入れ替わらない = 外形は必ず残る
- 同じ円の上に 4 点が並ぶ (どちらの対角線でもよい) ときは入れ替えない。丸めで分割が変わらないようにするため

【窓のまわりの循環の界】 窓があると、磁性体の中に回転も発散も無く面に平行な界 h_k (窓 k のまわりの循環 2π、ほかの窓は 0) が残る (msurf.c の h)。
押し出した形では h は z によらないので、断面の 2 次元の Laplace 問題で決まる。ψ_k = 窓 k の縁で 1、ほかの縁で 0 の調和関数、D_kl = ∫∇ψ_k・∇ψ_l dS とすると

  h_k = -2π Σ_l (D^-1)_kl z x ∇ψ_l、   Q_kl = ∫ h_k・h_l dV = 4π² T (D^-1)_kl      (T = 厚さ)

- 1 次の三角形要素の D は真の値より大きいので、4π² D^-1 は Q/T の下界。磁位 θ_k (窓のまわりで 1 増える多価の関数) を同じ要素で解いたエネルギー E_kl は
  E ≥ Q/4π²T の上界。両者の平均では、角の特異性による誤差がほぼ打ち消し合う。μr が大きい閉じた芯の ΔL は Q で決まるので、端面の分割を細分して解く
- 枝の循環 c_k = ∫ h_k・H dV の係数は、ψ_k の等高線に沿う H の積分を ψ と z について一様に平均したもの。等高線は折れ線 (三角形ごとの線分) で、
  どれも窓 k だけを 1 周するので、閉じた回路のまつわり数は分割によらず厳密に出る
- 場の計算の面電流 h x n は θ から作る (h = 2π∇θ) : 1 次の要素でも電流が辺で連続し、磁荷も発散も出ない
*/

#include "peec.h"

#define PR_MAXTRI 4000               // 端面 1 枚の三角形の上限

static double orient(const double *a, const double *b, const double *c)
{
	return ((b[0] - a[0]) * (c[1] - a[1])) - ((b[1] - a[1]) * (c[0] - a[0]));
}

static double dist2(const double *a, const double *b)
{
	return sqrt(((a[0] - b[0]) * (a[0] - b[0])) + ((a[1] - b[1]) * (a[1] - b[1])));
}

// 点 x と線分 a-b の距離
static double seg_dist(const double *x, const double *a, const double *b)
{
	const double l = dist2(a, b);
	double t = (((x[0] - a[0]) * (b[0] - a[0])) + ((x[1] - a[1]) * (b[1] - a[1]))) / (l * l);
	t = fmin(1, fmax(0, t));
	const double q[2] = {a[0] + (t * (b[0] - a[0])), a[1] + (t * (b[1] - a[1]))};
	return dist2(x, q);
}

// 点 x が輪郭 (n 点、点 i の次は next[i]。NULL なら順に 1 周) の中にあるか。輪郭がいくつもあれば、窓を除いた内側
static int poly_has(int n, const double *p, const int *next, const double *x)
{
	int in = 0;
	for (int i = 0; i < n; i++) {
		const double *b = &p[2 * i], *a = &p[2 * ((next != NULL) ? next[i] : ((i + 1) % n))];
		if (((a[1] > x[1]) != (b[1] > x[1])) && (x[0] < ((b[0] - a[0]) * (x[1] - a[1]) / (b[1] - a[1])) + a[0])) in = !in;
	}
	return in;
}

// 輪郭の点 i の次の点
static int poly_next(const dbody_t *b, int i)
{
	for (int k = 0; k <= b->nhole; k++) {
		if (i == b->cst[k + 1] - 1) return b->cst[k];
	}
	return i + 1;
}

/*
輪郭 b->poly [2 npoly] を調べて整える : 重なった点を除き、外形を反時計回り、窓を時計回りにし、原点を外接する長方形の中心へ移す
(c1, c2 = 端面の中心、r = 外接円の半径)。使えなければ理由を返す
*/
const char *prism_check(dbody_t *b)
{
	double *p = b->poly, lo[2], hi[2];
	int n = 0;
	b->cst[b->nhole + 1] = b->npoly;
	if (b->npoly < 3) return "mpath : at least 3 points are required";
	for (int k = 0; k < 2; k++) lo[k] = hi[k] = p[k];
	for (int i = 0; i < b->cst[1]; i++) {
		for (int k = 0; k < 2; k++) {
			lo[k] = fmin(lo[k], p[(2 * i) + k]);
			hi[k] = fmax(hi[k], p[(2 * i) + k]);
		}
	}
	b->r = 0.5 * dist2(lo, hi);
	if (b->r <= 0) return "mpath : the outline is empty";
	b->area = 0;
	for (int k = 0, i = 0; k <= b->nhole; k++) {
		const int n0 = n, end = b->cst[k + 1];
		double a = 0;
		for (; i < end; i++) {
			// 外形の大きさの 1e-9 倍以内の点は同じ点 (円弧と折れ線の継ぎ目)
			const double x[2] = {p[2 * i], p[(2 * i) + 1]};
			if ((n > n0) && (dist2(x, &p[2 * (n - 1)]) <= 1e-9 * b->r)) continue;
			p[2 * n] = x[0];
			p[(2 * n) + 1] = x[1];
			n++;
		}
		while ((n > n0 + 1) && (dist2(&p[2 * n0], &p[2 * (n - 1)]) <= 1e-9 * b->r)) n--;
		b->cst[k] = n0;
		if (n - n0 < 3) return "mpath : at least 3 points are required";
		for (int j = n0; j < n; j++) {
			const double *x = &p[2 * j], *y = &p[2 * ((j == n - 1) ? n0 : (j + 1))];
			a += 0.5 * (((x[0] - lo[0]) * (y[1] - lo[1])) - ((x[1] - lo[1]) * (y[0] - lo[0])));
		}
		for (int j = 0; ((k == 0) ? (a < 0) : (a > 0)) && (j < (n - n0) / 2); j++) {
			for (int c = 0; c < 2; c++) {
				const double t = p[(2 * (n0 + j)) + c];
				p[(2 * (n0 + j)) + c] = p[(2 * (n - 1 - j)) + c];
				p[(2 * (n - 1 - j)) + c] = t;
			}
		}
		b->area += (k == 0) ? fabs(a) : -fabs(a);
	}
	b->npoly = b->cst[b->nhole + 1] = n;
	for (int k = 0; k < 3; k++) {
		b->c1[k] += (0.5 * (lo[0] + hi[0]) * b->ax[0][k]) + (0.5 * (lo[1] + hi[1]) * b->ax[1][k]);
		b->c2[k] = b->c1[k] + (b->thick * b->ax[2][k]);
	}
	for (int i = 0; i < 2 * n; i++) p[i] -= 0.5 * (lo[i % 2] + hi[i % 2]);
	// 折り返しと、離れた辺どうしの接触・交差・狭すぎるすき間
	for (int i = 0; i < n; i++) {
		const int i1 = poly_next(b, i);
		const double *x = &p[2 * i], *y = &p[2 * i1], *z = &p[2 * poly_next(b, i1)];
		const double c = ((y[0] - x[0]) * (z[0] - y[0])) + ((y[1] - x[1]) * (z[1] - y[1]));
		if ((c < 0) && (fabs(orient(x, y, z)) <= 1e-2 * fabs(c))) return "mpath : the outline turns back on itself";
		for (int j = i + 1; j < n; j++) {
			const int j1 = poly_next(b, j);
			const double *u = &p[2 * j], *v = &p[2 * j1];
			if ((j == i1) || (j1 == i)) continue;
			if ((orient(x, y, u) * orient(x, y, v) < 0) && (orient(u, v, x) * orient(u, v, y) < 0)) return "mpath : the outline crosses itself";
			const double g = fmin(fmin(seg_dist(x, u, v), seg_dist(y, u, v)), fmin(seg_dist(u, x, y), seg_dist(v, x, y)));
			if (g < 1e-4 * b->r) return "mpath : two edges of the outline touch or are closer than 1e-4 x the half diagonal";
		}
	}
	// 交差は無いので、1 点で中か外かが決まる
	for (int k = 1; k <= b->nhole; k++) {
		for (int l = 0; l <= b->nhole; l++) {
			if (l == k) continue;
			if (poly_has(b->cst[l + 1] - b->cst[l], &p[2 * b->cst[l]], NULL, &p[2 * b->cst[k]]) != (l == 0)) return "mpath : a hole must lie inside the outline and outside the other holes";
		}
	}
	return NULL;
}

// 平均の幅 = 2 x 面積 / 周長 (細長い帯なら帯の幅)
double prism_width(const dbody_t *b)
{
	double l = 0;
	for (int i = 0; i < b->npoly; i++) l += dist2(&b->poly[2 * i], &b->poly[2 * poly_next(b, i)]);
	return 2 * b->area / l;
}

// 三角形分割 : v = 頂点、n = 辺 (v[k], v[k + 1]) の向こうの三角形 (-1 = 境界)
typedef struct {
	int    np, nt, mp, mt;
	double *x;
	int    *v, *n;
} tri_t;

static void link_tri(tri_t *t, int a, int k, int b)
{
	const int p = t->v[(3 * a) + k], q = t->v[(3 * a) + ((k + 1) % 3)];
	t->n[(3 * a) + k] = b;
	for (int j = 0; (b >= 0) && (j < 3); j++) {
		if ((t->v[(3 * b) + j] == q) && (t->v[(3 * b) + ((j + 1) % 3)] == p)) t->n[(3 * b) + j] = a;
	}
}

static void set_tri(tri_t *t, int a, int p, int q, int r)
{
	t->v[3 * a] = p;
	t->v[(3 * a) + 1] = q;
	t->v[(3 * a) + 2] = r;
	t->n[3 * a] = t->n[(3 * a) + 1] = t->n[(3 * a) + 2] = -1;
}

// 三角形 (a, b, c) の外接円の中に d があれば 1 (大きさで割り、丸めの分の余裕を取る)
static int in_circle(const double *a, const double *b, const double *c, const double *d)
{
	double m[3][3], s = 0;
	for (int i = 0; i < 3; i++) {
		const double *p = (i == 0) ? a : (i == 1) ? b : c;
		m[i][0] = p[0] - d[0];
		m[i][1] = p[1] - d[1];
		m[i][2] = (m[i][0] * m[i][0]) + (m[i][1] * m[i][1]);
		s = fmax(s, m[i][2]);
	}
	const double det = (m[0][0] * ((m[1][1] * m[2][2]) - (m[1][2] * m[2][1])))
	                 - (m[0][1] * ((m[1][0] * m[2][2]) - (m[1][2] * m[2][0])))
	                 + (m[0][2] * ((m[1][0] * m[2][1]) - (m[1][1] * m[2][0])));
	return det > 1e-9 * s * s;
}

// 対角線の入れ替えで Delaunay 分割にする
static void delaunay(tri_t *t)
{
	int change = 1;
	for (int it = 0; change && (it < 10000); it++) {
		change = 0;
		for (int a = 0; a < t->nt; a++) {
			for (int k = 0; k < 3; k++) {
				const int b = t->n[(3 * a) + k];
				int j = 0;
				if (b < 0) continue;
				while (t->n[(3 * b) + j] != a || (t->v[(3 * b) + j] != t->v[(3 * a) + ((k + 1) % 3)])) j++;
				const int p = t->v[(3 * a) + k], q = t->v[(3 * a) + ((k + 1) % 3)], r = t->v[(3 * a) + ((k + 2) % 3)], s = t->v[(3 * b) + ((j + 2) % 3)];
				const double *xp = &t->x[2 * p], *xq = &t->x[2 * q], *xr = &t->x[2 * r], *xs = &t->x[2 * s];
				if (!in_circle(xp, xq, xr, xs)) continue;
				const double e = 1e-12 * dist2(xr, xs) * dist2(xr, xs);
				if ((orient(xr, xp, xs) <= e) || (orient(xs, xq, xr) <= e)) continue;
				const int n1 = t->n[(3 * a) + ((k + 1) % 3)], n2 = t->n[(3 * a) + ((k + 2) % 3)];        // q-r、r-p の向こう
				const int n3 = t->n[(3 * b) + ((j + 1) % 3)], n4 = t->n[(3 * b) + ((j + 2) % 3)];        // p-s、s-q の向こう
				set_tri(t, a, r, p, s);
				set_tri(t, b, s, q, r);
				link_tri(t, a, 0, n2);
				link_tri(t, a, 1, n3);
				link_tri(t, a, 2, b);
				link_tri(t, b, 0, n4);
				link_tri(t, b, 1, n1);
				change = 1;
				break;
			}
		}
	}
}

// 境界の辺 p-q の上の点 m を入れる
static int split_edge(tri_t *t, int p, int q, int m)
{
	for (int a = 0; a < t->nt; a++) {
		for (int k = 0; k < 3; k++) {
			if ((t->v[(3 * a) + k] != p) || (t->v[(3 * a) + ((k + 1) % 3)] != q)) continue;
			const int r = t->v[(3 * a) + ((k + 2) % 3)], n1 = t->n[(3 * a) + ((k + 1) % 3)], n2 = t->n[(3 * a) + ((k + 2) % 3)], b = t->nt;
			if (t->nt >= t->mt) return 1;
			t->nt++;
			set_tri(t, a, r, p, m);
			set_tri(t, b, m, q, r);
			link_tri(t, a, 0, n2);
			link_tri(t, a, 2, b);
			link_tri(t, b, 1, n1);
			return 0;
		}
	}
	return 1;
}

// 中の点 m を含む三角形を 3 つに分ける
static int split_tri(tri_t *t, int m)
{
	const double *x = &t->x[2 * m];
	if (t->nt + 2 > t->mt) return 1;
	for (int a = 0; a < t->nt; a++) {
		const int p = t->v[3 * a], q = t->v[(3 * a) + 1], r = t->v[(3 * a) + 2];
		if ((orient(&t->x[2 * p], &t->x[2 * q], x) < 0) || (orient(&t->x[2 * q], &t->x[2 * r], x) < 0) || (orient(&t->x[2 * r], &t->x[2 * p], x) < 0)) continue;
		const int n0 = t->n[3 * a], n1 = t->n[(3 * a) + 1], n2 = t->n[(3 * a) + 2], b = t->nt, c = t->nt + 1;
		t->nt += 2;
		set_tri(t, a, p, q, m);
		set_tri(t, b, q, r, m);
		set_tri(t, c, r, p, m);
		link_tri(t, a, 0, n0);
		link_tri(t, b, 0, n1);
		link_tri(t, c, 0, n2);
		link_tri(t, a, 1, b);
		link_tri(t, b, 1, c);
		link_tri(t, c, 1, a);
		return 0;
	}
	return 1;
}

// 角だけの多角形 (点の番号 id [n]) を耳切りで分ける
static int ear_clip(tri_t *t, int n, int *id)
{
	while (n > 3) {
		// 最も細くない耳 (周囲の 3 辺に対して面積が最大) を切る
		int best = -1;
		double q = 0;
		for (int i = 0; i < n; i++) {
			const int ia = id[(i + n - 1) % n], ib = id[i], ic = id[(i + 1) % n];
			const double *a = &t->x[2 * ia], *b = &t->x[2 * ib], *c = &t->x[2 * ic], o = orient(a, b, c);
			const double l = dist2(a, b) + dist2(b, c) + dist2(c, a), f = o / (l * l);
			int in = (o <= 1e-12 * l * l) || (f <= q);
			for (int k = 0; !in && (k < n); k++) {
				if ((id[k] == ia) || (id[k] == ib) || (id[k] == ic)) continue;
				const double *x = &t->x[2 * id[k]];
				if ((orient(a, b, x) >= 0) && (orient(b, c, x) >= 0) && (orient(c, a, x) >= 0)) in = 1;
			}
			if (in) continue;
			q = f;
			best = i;
		}
		if (best < 0) return 1;
		set_tri(t, t->nt++, id[(best + n - 1) % n], id[best], id[(best + 1) % n]);
		for (int i = best; i < n - 1; i++) id[i] = id[i + 1];
		n--;
	}
	set_tri(t, t->nt++, id[0], id[1], id[2]);
	for (int a = 0; a < t->nt; a++) {
		for (int b = 0; b < a; b++) {
			for (int k = 0; k < 9; k++) {
				if ((t->v[(3 * a) + (k / 3)] != t->v[(3 * b) + (((k % 3) + 1) % 3)]) || (t->v[(3 * a) + (((k / 3) + 1) % 3)] != t->v[(3 * b) + (k % 3)])) continue;
				t->n[(3 * a) + (k / 3)] = b;
				t->n[(3 * b) + (k % 3)] = a;
			}
		}
	}
	return 0;
}

// 線分 a-b が線分 u-v と交わるか、触れるか (端点を共有する場合は呼ぶ側で除く)
static int seg_meet(const double *a, const double *b, const double *u, const double *v)
{
	const double o1 = orient(a, b, u), o2 = orient(a, b, v), o3 = orient(u, v, a), o4 = orient(u, v, b);
	if ((o1 * o2 < 0) && (o3 * o4 < 0)) return 1;
	const double g = fmin(fmin(seg_dist(a, u, v), seg_dist(b, u, v)), fmin(seg_dist(u, a, b), seg_dist(v, a, b)));
	return g <= 1e-9 * (dist2(a, b) + dist2(u, v));
}

/*
窓を橋で外形につないで、1 本の (橋を往復する) 多角形にする。ring [n] = 外形の角、輪郭 k の角は hid[hs[k]] .. hid[hs[k + 1] - 1]。
橋は、見える角どうしのうち最も短いもの。戻り値 = 多角形の点の数 (0 = つなげない)
*/
static int bridge(const double *x, int n, int *ring, int nc, const int *hs, const int *hid, int *used)
{
	for (int k = 1; k < nc; k++) used[k] = 0;
	for (int it = 1; it < nc; it++) {
		double best = 1e300;
		int bi = -1, bk = 0, bj = 0;
		for (int k = 1; k < nc; k++) {
			for (int j = hs[k]; !used[k] && (j < hs[k + 1]); j++) {
				const double *b = &x[2 * hid[j]];
				for (int i = 0; i < n; i++) {
					const double *a = &x[2 * ring[i]], *a0 = &x[2 * ring[(i + n - 1) % n]], *a1 = &x[2 * ring[(i + 1) % n]], l = dist2(a, b);
					if (l >= best) continue;
					// 点 a の内側の角の中へ向かうか (同じ点が 2 度出てくるときの選び分け)
					const int l0 = orient(a0, a, b) > 0, l1 = orient(a, a1, b) > 0;
					if ((orient(a0, a, a1) > 0) ? !(l0 && l1) : !(l0 || l1)) continue;
					int bad = 0;
					for (int m = 0; !bad && (m < n); m++) {
						const int u = ring[m], v = ring[(m + 1) % n];
						if ((u == ring[i]) || (v == ring[i])) {
							// 同じ点から出る辺 : その先の点が橋の上に無ければよい
							const int w = (u == ring[i]) ? v : u;
							bad = (w != ring[i]) && (seg_dist(&x[2 * w], a, b) <= 1e-9 * l);
						}
						else bad = seg_meet(a, b, &x[2 * u], &x[2 * v]);
					}
					for (int q = 1; !bad && (q < nc); q++) {
						for (int m = hs[q]; !used[q] && !bad && (m < hs[q + 1]); m++) {
							const int u = hid[m], v = hid[(m + 1 < hs[q + 1]) ? (m + 1) : hs[q]];
							if ((u == hid[j]) || (v == hid[j])) bad = seg_dist(&x[2 * ((u == hid[j]) ? v : u)], a, b) <= 1e-9 * l;
							else bad = seg_meet(a, b, &x[2 * u], &x[2 * v]);
						}
					}
					if (bad) continue;
					best = l;
					bi = i;
					bk = k;
					bj = j;
				}
			}
		}
		if (bi < 0) return 0;
		// ... a, (窓を b から 1 周して) b, a, ...
		const int m = hs[bk + 1] - hs[bk];
		for (int i = n - 1; i > bi; i--) ring[i + m + 2] = ring[i];
		for (int j = 0; j <= m; j++) ring[bi + 1 + j] = hid[hs[bk] + ((bj - hs[bk] + j) % m)];
		ring[bi + m + 2] = ring[bi];
		n += m + 2;
		used[bk] = 1;
	}
	return n;
}

void prism_mesh_free(pmesh_t *m)
{
	free(m->next);
	free(m->cont);
	free(m->x);
	free(m->v);
	memset(m, 0, sizeof(pmesh_t));
}

/*
端面の三角形分割。境界の点は輪郭ごとに並べて o->nb 個 (o->x の先頭)。成功なら o を prism_mesh_free() で解放する
戻り値 : 0 = 成功、1 = メモリ不足、2 = 細かすぎる、3 = 分割できない
*/
int prism_mesh(const dbody_t *b, pmesh_t *o)
{
	const int n = b->npoly, nc = b->nhole + 1;
	const double *p = b->poly, h = b->h;
	double per = 0;
	memset(o, 0, sizeof(pmesh_t));
	for (int i = 0; i < n; i++) per += ceil(dist2(&p[2 * i], &p[2 * poly_next(b, i)]) / h) + 2;
	// 点の数の見積もり : 境界、その内側の列、六角格子 (1 点の面積 √3/2 h²)
	const double est = (2 * per) + (3 * b->area / (h * h)) + 16;
	if (est > PR_MAXTRI) return 2;
	tri_t t;
	memset(&t, 0, sizeof(t));
	t.mp = (int)est + n + 16;
	t.mt = (2 * t.mp) + 16;
	t.x = (double *)malloc((size_t)2 * t.mp * sizeof(double));
	t.v = (int *)malloc((size_t)3 * t.mt * sizeof(int));
	t.n = (int *)malloc((size_t)3 * t.mt * sizeof(int));
	int *next = (int *)malloc((size_t)t.mp * sizeof(int)), *cont = (int *)malloc((size_t)t.mp * sizeof(int));
	int *id = (int *)malloc(((size_t)5 * n + (2 * nc)) * sizeof(int)), ret = 1, m = 0;
	int hs[PRISM_MAXHOLE + 2], used[PRISM_MAXHOLE + 2];
	if ((t.x == NULL) || (t.v == NULL) || (t.n == NULL) || (next == NULL) || (cont == NULL) || (id == NULL)) goto done;
	ret = 3;

	// 境界の点。id [n] = 輪郭の点の番号
	int *corner = &id[n], *cid = &id[2 * n], *ring = &id[3 * n];
	for (int i = 0; i < n; i++) {
		const int i1 = poly_next(b, i);
		const double *a = &p[2 * i], *c = &p[2 * i1], *d = &p[2 * poly_next(b, i1)];
		const double q = orient(a, c, d), g = ((c[0] - a[0]) * (d[0] - c[0])) + ((c[1] - a[1]) * (d[1] - c[1]));
		corner[i1] = fabs(atan2(q, g)) > PI / 9;
	}
	for (int k = 0; k < nc; k++) {
		const int n0 = t.np;
		for (int i = b->cst[k]; i < b->cst[k + 1]; i++) {
			const int i1 = poly_next(b, i), e1 = corner[i], e2 = corner[i1];
			const double *a = &p[2 * i], *c = &p[2 * i1], l = dist2(a, c);
			const int nd = (int)fmax((e1 && e2) ? 2 : 1, ceil((l / h) - 1e-9));
			id[i] = t.np;
			for (int j = 0; j < nd; j++) {
				const double s = (e1 && !e2) ? (l - rod_pos(1, nd - j, nd, l, 3 * h, 1)) : rod_pos(e2, j, nd, l, 3 * h, !e1);
				for (int q = 0; q < 2; q++) t.x[(2 * t.np) + q] = a[q] + (s / l * (c[q] - a[q]));
				cont[t.np] = k;
				next[t.np] = t.np + 1;
				t.np++;
			}
		}
		next[t.np - 1] = n0;
	}
	const int nb = t.np;
	// 角 (一直線でない点) だけで耳切りし、残りの点は境界の辺に入れる
	for (int k = 0; k < nc; k++) {
		hs[k] = m;
		for (int i = b->cst[k]; i < b->cst[k + 1]; i++) {
			const int i0 = (i > b->cst[k]) ? (i - 1) : (b->cst[k + 1] - 1);
			const double *a = &t.x[2 * id[i0]], *c = &t.x[2 * id[i]], *d = &t.x[2 * id[poly_next(b, i)]];
			if (fabs(orient(a, c, d)) > 1e-9 * dist2(a, c) * dist2(c, d)) cid[m++] = id[i];
		}
		if (m - hs[k] < 3) goto done;
	}
	hs[nc] = m;
	for (int i = 0; i < hs[1]; i++) ring[i] = cid[i];
	const int nr = bridge(t.x, hs[1], ring, nc, hs, cid, used);
	if ((nr == 0) || ear_clip(&t, nr, ring)) goto done;
	delaunay(&t);
	for (int k = 0; k < nc; k++) {
		for (int i = hs[k]; i < hs[k + 1]; i++) {
			const int e = cid[(i + 1 < hs[k + 1]) ? (i + 1) : hs[k]];
			for (int a = cid[i], q = next[a]; q != e; a = q, q = next[q]) {
				if (split_edge(&t, a, e, q)) goto done;
			}
		}
	}
	delaunay(&t);

	// 中の点 : 境界の線分ごとに正三角形の頂点の位置、残りは六角格子。どの線分からも、ほかの点からも離れているものだけ
	const double c60 = 0.5 * sqrt(3), hx = h * 1.05, x0 = -b->r - (0.317 * h), y0 = -b->r - (0.291 * h);
	const int nx = (int)ceil(2 * b->r / hx) + 2, ny = (int)ceil(2 * b->r / (hx * c60)) + 2;
	if ((double)nx * ny > 4e6) {
		ret = 2;
		goto done;
	}
	for (int i = 0; i < nb + (nx * ny); i++) {
		double y[2], s = h;
		if (i < nb) {
			const double *a = &t.x[2 * i], *c = &t.x[2 * next[i]];
			s = dist2(a, c);
			y[0] = (0.5 * (a[0] + c[0])) - (c60 * (c[1] - a[1]));
			y[1] = (0.5 * (a[1] + c[1])) + (c60 * (c[0] - a[0]));
		}
		else {
			const int k = i - nb, r = k / nx;
			y[0] = x0 + (hx * ((k % nx) + ((r % 2) ? 0.5 : 0)));
			y[1] = y0 + (hx * c60 * r);
		}
		if (!poly_has(nb, t.x, next, y)) continue;
		int ok = 1;
		for (int k = 0; ok && (k < nb); k++) ok = seg_dist(y, &t.x[2 * k], &t.x[2 * next[k]]) > 0.6 * s;
		for (int k = nb; ok && (k < t.np); k++) ok = dist2(y, &t.x[2 * k]) > 0.7 * s;
		if (!ok) continue;
		if (t.np >= t.mp) {
			ret = 2;
			goto done;
		}
		t.x[2 * t.np] = y[0];
		t.x[(2 * t.np) + 1] = y[1];
		if (split_tri(&t, t.np++)) goto done;
		delaunay(&t);
	}
	// 検算 : 三角形の数 (Euler の式)、面積、向き
	double sum = 0;
	for (int a = 0; a < t.nt; a++) {
		const double q = orient(&t.x[2 * t.v[3 * a]], &t.x[2 * t.v[(3 * a) + 1]], &t.x[2 * t.v[(3 * a) + 2]]);
		if (q <= 0) goto done;
		sum += 0.5 * q;
	}
	if ((t.nt != (2 * t.np) - 2 - nb + (2 * b->nhole)) || (fabs(sum - b->area) > 1e-9 * b->area)) goto done;
	o->nb = nb;
	o->np = t.np;
	o->nt = t.nt;
	o->x = t.x;
	o->v = t.v;
	o->next = next;
	o->cont = cont;
	t.x = NULL;
	t.v = next = cont = NULL;
	ret = 0;
done:
	free(t.x);
	free(t.v);
	free(t.n);
	free(next);
	free(cont);
	free(id);
	return ret;
}

typedef struct {
	int p, q, t;                  // 端点 (p < q) と、三角形 x 3 + 辺
} edge_t;

static int cmp_edge(const void *a, const void *b)
{
	const edge_t *s = (const edge_t *)a, *t = (const edge_t *)b;
	if (s->p != t->p) return (s->p < t->p) ? -1 : 1;
	if (s->q != t->q) return (s->q < t->q) ? -1 : 1;
	return (s->t < t->t) ? -1 : 1;
}

// 辺 (v[k], v[k + 1]) の向こうの三角形の「三角形 x 3 + 辺」を n に入れる (-1 = 境界)
int tri_adjacency(int nt, const int *v, int *n)
{
	edge_t *e = (edge_t *)malloc((size_t)3 * nt * sizeof(edge_t));
	if (e == NULL) return 1;
	for (int i = 0; i < 3 * nt; i++) {
		const int p = v[i], q = v[((i / 3) * 3) + ((i + 1) % 3)];
		e[i].p = (p < q) ? p : q;
		e[i].q = (p < q) ? q : p;
		e[i].t = i;
		n[i] = -1;
	}
	qsort(e, (size_t)3 * nt, sizeof(edge_t), cmp_edge);
	for (int i = 0; i + 1 < 3 * nt; i++) {
		if ((e[i].p != e[i + 1].p) || (e[i].q != e[i + 1].q)) continue;
		n[e[i].t] = e[i + 1].t;
		n[e[i + 1].t] = e[i].t;
	}
	free(e);
	return 0;
}

// 細分した分割 : cont [np] = 境界の点の輪郭 (-1 = 中)、w [3 nt] = 辺の重み (cot/2)
typedef struct {
	int    np, nt;
	double *x, *w;
	int    *v, *n, *cont;
} fem_t;

static void fem_free(fem_t *f)
{
	free(f->x);
	free(f->w);
	free(f->v);
	free(f->n);
	free(f->cont);
	memset(f, 0, sizeof(fem_t));
}

// f の辺の中点を足して 4 分割した g を作る (f の点は同じ番号のまま先頭に残る)
static int refine(const fem_t *f, fem_t *g)
{
	int ne = 0, *m = (int *)malloc((size_t)3 * f->nt * sizeof(int));
	memset(g, 0, sizeof(fem_t));
	if (m == NULL) return 1;
	for (int i = 0; i < 3 * f->nt; i++) m[i] = ((f->n[i] >= 0) && (f->n[i] < i)) ? m[f->n[i]] : (f->np + ne++);
	g->np = f->np + ne;
	g->nt = 4 * f->nt;
	g->x = (double *)malloc((size_t)2 * g->np * sizeof(double));
	g->cont = (int *)malloc((size_t)g->np * sizeof(int));
	g->v = (int *)malloc((size_t)3 * g->nt * sizeof(int));
	g->n = (int *)malloc((size_t)3 * g->nt * sizeof(int));
	int bad = (g->x == NULL) || (g->cont == NULL) || (g->v == NULL) || (g->n == NULL);
	if (!bad) {
		memcpy(g->x, f->x, (size_t)2 * f->np * sizeof(double));
		memcpy(g->cont, f->cont, (size_t)f->np * sizeof(int));
		for (int i = 0; i < 3 * f->nt; i++) {
			const int p = f->v[i], q = f->v[((i / 3) * 3) + ((i + 1) % 3)];
			for (int c = 0; c < 2; c++) g->x[(2 * m[i]) + c] = 0.5 * (f->x[(2 * p) + c] + f->x[(2 * q) + c]);
			g->cont[m[i]] = (f->n[i] < 0) ? f->cont[p] : -1;
		}
		for (int a = 0; a < f->nt; a++) {
			for (int k = 0; k < 3; k++) {
				int *t = &g->v[3 * ((4 * a) + k)];
				t[0] = f->v[(3 * a) + k];
				t[1] = m[(3 * a) + k];
				t[2] = m[(3 * a) + ((k + 2) % 3)];
				g->v[(3 * ((4 * a) + 3)) + k] = m[(3 * a) + k];
			}
		}
		bad = tri_adjacency(g->nt, g->v, g->n);
	}
	free(m);
	return bad;
}

// 剛性行列 (Laplace) を掛ける。fix != NULL なら、境界の点の行と列は 0
static void stiff(const fem_t *f, const int *fix, const double *x, double *y)
{
	for (int i = 0; i < f->np; i++) y[i] = 0;
	for (int i = 0; i < 3 * f->nt; i++) {
		const int p = f->v[i], q = f->v[((i / 3) * 3) + ((i + 1) % 3)];
		const double d = f->w[i] * (x[p] - x[q]);
		y[p] += d;
		y[q] -= d;
	}
	for (int i = 0; (fix != NULL) && (i < f->np); i++) {
		if (fix[i] >= 0) y[i] = 0;
	}
}

// 対角の前処理つき共役勾配法。x は初期値、r は右辺 - A x (壊す)、wk [3 np]
static int fem_cg(const fem_t *f, const int *fix, const double *dg, double *x, double *r, double *wk)
{
	const int n = f->np;
	double *p = wk, *q = &wk[n], *z = &wk[2 * n], rz = 0, r0;
	for (int i = 0; i < n; i++) {
		if ((fix != NULL) && (fix[i] >= 0)) r[i] = 0;
		p[i] = r[i] / dg[i];
		rz += r[i] * p[i];
	}
	r0 = rz;
	for (int it = 0; (it < 20 * n) && (rz > 1e-24 * r0); it++) {
		double pq = 0, rn = 0;
		stiff(f, fix, p, q);
		for (int i = 0; i < n; i++) pq += p[i] * q[i];
		if (!(pq > 0)) return 1;
		const double al = rz / pq;
		for (int i = 0; i < n; i++) {
			x[i] += al * p[i];
			r[i] -= al * q[i];
			z[i] = r[i] / dg[i];
			rn += r[i] * z[i];
		}
		for (int i = 0; i < n; i++) p[i] = z[i] + (rn / rz * p[i]);
		rz = rn;
	}
	return !(rz <= 1e-20 * r0);
}

// 窓 k の縁から外形までの三角形の列を横切る辺に、窓を左回りに 1 周すると 1 増える段差 jp [3 nt] を置く
static int cut_jump(const fem_t *f, int k, double *jp, int *from, int *que)
{
	int nq = 0, end = -1;
	for (int i = 0; i < 3 * f->nt; i++) jp[i] = 0;
	for (int a = 0; a < f->nt; a++) from[a] = -1;
	for (int i = 0; i < 3 * f->nt; i++) {
		if ((f->n[i] >= 0) || (f->cont[f->v[i]] != k) || (from[i / 3] >= 0)) continue;
		from[i / 3] = i;                        // 入ってきた辺 (三角形 i / 3 の側の番号)
		que[nq++] = i / 3;
	}
	for (int s = 0; (end < 0) && (s < nq); s++) {
		for (int j = 0; (end < 0) && (j < 3); j++) {
			const int i = (3 * que[s]) + j, o = f->n[i];
			if ((o < 0) && (f->cont[f->v[i]] == 0)) end = i;
			if ((o < 0) || (from[o / 3] >= 0)) continue;
			from[o / 3] = o;
			que[nq++] = o / 3;
		}
	}
	if (end < 0) return 1;
	// 三角形から外へ出る辺は、その向き (反時計回り) が窓を左回りする向き
	jp[end] = 1;
	for (int i = from[end / 3];; i = from[f->n[i] / 3]) {
		jp[i] = -1;
		if (f->n[i] < 0) break;
		jp[f->n[i]] = 1;
	}
	return 0;
}

// 細分 lv 回の前の三角形 a の辺 k に沿う磁位の差 (refine() の番号 : 辺 k の前半は子 k の辺 0、後半は次の子の辺 2)
static double edge_diff(const fem_t *f, const double *z, const double *jp, int a, int k, int lv)
{
	if (lv > 0) return edge_diff(f, z, jp, (4 * a) + k, 0, lv - 1) + edge_diff(f, z, jp, (4 * a) + ((k + 1) % 3), 2, lv - 1);
	return z[f->v[(3 * a) + ((k + 1) % 3)]] - z[f->v[(3 * a) + k]] + jp[(3 * a) + k];
}

// 対称正定値の小さな行列の逆 (Gauss-Jordan)
static int small_inv(int n, double *a)
{
	for (int k = 0; k < n; k++) {
		const double d = a[(k * n) + k];
		if (!(d > 0)) return 1;
		a[(k * n) + k] = 1;
		for (int j = 0; j < n; j++) a[(k * n) + j] /= d;
		for (int i = 0; i < n; i++) {
			if (i == k) continue;
			const double c = a[(i * n) + k];
			a[(i * n) + k] = 0;
			for (int j = 0; j < n; j++) a[(i * n) + j] -= c * a[(k * n) + j];
		}
	}
	return 0;
}

void prism_harm_free(pharm_t *o)
{
	free(o->q);
	free(o->h);
	free(o->seg);
	free(o->sk);
	memset(o, 0, sizeof(pharm_t));
}

// 窓のまわりの循環の界 (冒頭の説明)。m = 端面の分割。成功なら o を prism_harm_free() で解放する。0 = 成功、1 = メモリ不足か解けない
#define PR_NFEM 30000                // 細分した三角形の数の目安
int prism_harm(const dbody_t *b, const pmesh_t *m, pharm_t *o)
{
	const int nh = b->nhole;
	int ret = 1, lvl = 0;
	fem_t f, g;
	double *dg = NULL, *psi = NULL, *th = NULL, *jp = NULL, *wk = NULL, *e = NULL;
	int *iw = NULL;
	memset(o, 0, sizeof(pharm_t));
	memset(&f, 0, sizeof(f));
	o->nh = nh;
	f.np = m->np;
	f.nt = m->nt;
	f.x = (double *)malloc((size_t)2 * m->np * sizeof(double));
	f.v = (int *)malloc((size_t)3 * m->nt * sizeof(int));
	f.n = (int *)malloc((size_t)3 * m->nt * sizeof(int));
	f.cont = (int *)malloc((size_t)m->np * sizeof(int));
	if ((f.x == NULL) || (f.v == NULL) || (f.n == NULL) || (f.cont == NULL)) goto done;
	memcpy(f.x, m->x, (size_t)2 * m->np * sizeof(double));
	memcpy(f.v, m->v, (size_t)3 * m->nt * sizeof(int));
	for (int i = 0; i < m->np; i++) f.cont[i] = (i < m->nb) ? m->cont[i] : -1;
	if (tri_adjacency(f.nt, f.v, f.n)) goto done;
	for (; (lvl < 2) || (4 * f.nt <= PR_NFEM); lvl++) {
		if (refine(&f, &g)) {
			fem_free(&g);
			goto done;
		}
		fem_free(&f);
		f = g;
	}
	const size_t np = (size_t)f.np, n3 = (size_t)3 * f.nt;
	f.w = (double *)malloc(n3 * sizeof(double));
	dg = (double *)calloc(np, sizeof(double));
	psi = (double *)calloc(np * nh, sizeof(double));
	th = (double *)calloc(np * nh, sizeof(double));
	jp = (double *)malloc(n3 * nh * sizeof(double));
	wk = (double *)malloc(4 * np * sizeof(double));
	iw = (int *)malloc((size_t)2 * f.nt * sizeof(int));
	e = (double *)calloc((size_t)nh * nh, sizeof(double));
	o->q = (double *)calloc((size_t)nh * nh, sizeof(double));
	o->h = (double *)calloc((size_t)2 * nh * m->nt, sizeof(double));
	o->seg = (double *)malloc((size_t)8 * nh * m->nt * sizeof(double));
	o->sk = (int *)malloc((size_t)2 * nh * m->nt * sizeof(int));
	if ((f.w == NULL) || (dg == NULL) || (psi == NULL) || (th == NULL) || (jp == NULL) || (wk == NULL) || (iw == NULL) || (e == NULL)
	 || (o->q == NULL) || (o->h == NULL) || (o->seg == NULL) || (o->sk == NULL)) goto done;
	for (int i = 0; i < 3 * f.nt; i++) {
		const int t = (i / 3) * 3, p = f.v[i], q = f.v[t + ((i + 1) % 3)], r = f.v[t + ((i + 2) % 3)];
		const double *a = &f.x[2 * p], *c = &f.x[2 * q], *d = &f.x[2 * r];
		f.w[i] = 0.5 * (((a[0] - d[0]) * (c[0] - d[0])) + ((a[1] - d[1]) * (c[1] - d[1]))) / orient(a, c, d);
		dg[p] += f.w[i];
		dg[q] += f.w[i];
	}
	double *r = &wk[3 * np];
	for (int k = 0; k < nh; k++) {
		double *y = &psi[k * np], *z = &th[k * np], *jk = &jp[k * n3];
		for (size_t i = 0; i < np; i++) y[i] = (f.cont[i] == k + 1) ? 1 : 0;
		stiff(&f, NULL, y, r);
		for (size_t i = 0; i < np; i++) r[i] = -r[i];
		if (fem_cg(&f, f.cont, dg, y, r, wk)) goto done;
		// 多価の磁位 : Σ w (z_q - z_p + J)² を最小にする
		if (cut_jump(&f, k + 1, jk, iw, &iw[f.nt])) goto done;
		for (size_t i = 0; i < np; i++) r[i] = 0;
		for (size_t i = 0; i < n3; i++) {
			r[f.v[i]] += f.w[i] * jk[i];
			r[f.v[((i / 3) * 3) + ((i + 1) % 3)]] -= f.w[i] * jk[i];
		}
		if (fem_cg(&f, NULL, dg, z, r, wk)) goto done;
	}
	for (int k = 0; k < nh; k++) {
		for (int l = 0; l < nh; l++) {
			const double *yk = &psi[k * np], *yl = &psi[l * np], *zk = &th[k * np], *zl = &th[l * np], *jk = &jp[k * n3], *jl = &jp[l * n3];
			for (size_t i = 0; i < n3; i++) {
				const int p = f.v[i], q = f.v[((i / 3) * 3) + ((i + 1) % 3)];
				o->q[(k * nh) + l] += f.w[i] * ((yk[q] - yk[p]) * (yl[q] - yl[p]));
				e[(k * nh) + l] += f.w[i] * ((zk[q] - zk[p] + jk[i]) * (zl[q] - zl[p] + jl[i]));
			}
		}
	}
	if (small_inv(nh, o->q)) goto done;
	for (int k = 0; k < nh; k++) {
		for (int l = 0; l <= k; l++) {
			const double x = 0.25 * (o->q[(k * nh) + l] + o->q[(l * nh) + k] + e[(k * nh) + l] + e[(l * nh) + k]);
			e[(k * nh) + l] = e[(l * nh) + k] = x;
		}
	}
	for (int k = 0; k < nh * nh; k++) o->q[k] = 4 * PI * PI * b->thick * e[k];
	// 元の分割の三角形ごとの h = 2π∇θ (辺に沿う差は細かい分割の和。辺の両側で同じ値なので、面電流 h x n の発散は厳密に 0) と、
	// ψ の等高線 (Gauss の 2 点の高さ)
	for (int l = 0; l < nh; l++) {
		const double *y = &psi[l * np], *z1 = &th[l * np], *jl = &jp[l * n3];
		for (int a = 0; a < m->nt; a++) {
			const int *v = &m->v[3 * a];
			const double *x[3] = {&m->x[2 * v[0]], &m->x[2 * v[1]], &m->x[2 * v[2]]}, ar = orient(x[0], x[1], x[2]);
			const double d1 = edge_diff(&f, z1, jl, a, 0, lvl), d2 = -edge_diff(&f, z1, jl, a, 2, lvl);
			// 頂点 0 から見た差 d1 (頂点 1)、d2 (頂点 2)
			o->h[2 * (((size_t)l * m->nt) + a)] = 2 * PI * ((d1 * (x[2][1] - x[0][1])) - (d2 * (x[1][1] - x[0][1]))) / ar;
			o->h[(2 * (((size_t)l * m->nt) + a)) + 1] = 2 * PI * ((d2 * (x[1][0] - x[0][0])) - (d1 * (x[2][0] - x[0][0]))) / ar;
			for (int s = 0; s < 2; s++) {
				const double z = s ? 0.7886751345948129 : 0.2113248654051871;
				double *u = &o->seg[4 * o->ns];
				int cnt = 0;
				for (int i = 0; i < 3; i++) {
					// 辺 : 上る辺と下る辺が 1 本ずつ。窓 (ψ の高い側) を左に見る向きは、下る辺から上る辺へ。交点は両側の三角形で同じ値になるように番号の順に計算する
					const int p = v[i], q = v[(i + 1) % 3], up = (y[q] > z), lo = (p < q) ? p : q, hi = (p < q) ? q : p;
					if ((y[p] > z) == up) continue;
					const double t = (z - y[lo]) / (y[hi] - y[lo]);
					for (int c = 0; c < 2; c++) u[(up ? 2 : 0) + c] = m->x[(2 * lo) + c] + (t * (m->x[(2 * hi) + c] - m->x[(2 * lo) + c]));
					cnt++;
				}
				if (cnt == 2) o->sk[o->ns++] = l;
			}
		}
	}
	ret = 0;
done:
	fem_free(&f);
	free(dg);
	free(psi);
	free(th);
	free(jp);
	free(wk);
	free(iw);
	free(e);
	if (ret) prism_harm_free(o);
	return ret;
}
