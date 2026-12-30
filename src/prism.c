/*
prism.c

多角形を押し出した磁性体 (mprism) の外形と、その端面の三角形分割

- 外形 (mpath) は面内の座標 (u, v) の折れ線と円弧。閉じた単純な多角形で、向きはどちらでもよい (反時計回りにそろえる)
- 辺は目標の長さ h で分け、角 (折れ角 20 度以上) に近い側を細かくする (rod_pos と同じ規則)。側面と両端面は同じ点を使うので、面は必ず閉じる
- 端面 : 角だけの多角形を耳切りで三角形に分け、辺の点を境界の辺の上に入れ、中の点 (境界の内側の 1 列と六角格子) を加える。
  点を入れるたびに、対角線の入れ替えで Delaunay 分割に直す。境界の辺は隣が無いので入れ替わらない = 外形は必ず残る
- 同じ円の上に 4 点が並ぶ (どちらの対角線でもよい) ときは入れ替えない。丸めで分割が変わらないようにするため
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

static int poly_has(int n, const double *p, const double *x)
{
	int in = 0;
	for (int i = 0, j = n - 1; i < n; j = i++) {
		const double *a = &p[2 * i], *b = &p[2 * j];
		if (((a[1] > x[1]) != (b[1] > x[1])) && (x[0] < ((b[0] - a[0]) * (x[1] - a[1]) / (b[1] - a[1])) + a[0])) in = !in;
	}
	return in;
}

/*
外形 b->poly [2 npoly] を調べて整える : 重なった点を除き、反時計回りにし、原点を外接する長方形の中心へ移す (c1, c2 = 端面の中心、r = 外接円の半径)。
使えなければ理由を返す
*/
const char *prism_check(dbody_t *b)
{
	double *p = b->poly, lo[2], hi[2], a = 0;
	int n = 0;
	if (b->npoly < 3) return "mpath : at least 3 points are required";
	for (int k = 0; k < 2; k++) lo[k] = hi[k] = p[k];
	for (int i = 0; i < b->npoly; i++) {
		for (int k = 0; k < 2; k++) {
			lo[k] = fmin(lo[k], p[(2 * i) + k]);
			hi[k] = fmax(hi[k], p[(2 * i) + k]);
		}
	}
	b->r = 0.5 * dist2(lo, hi);
	if (b->r <= 0) return "mpath : the outline is empty";
	for (int i = 0; i < b->npoly; i++) {
		// 外形の大きさの 1e-9 倍以内の点は同じ点 (円弧と折れ線の継ぎ目)
		const double x[2] = {p[2 * i], p[(2 * i) + 1]};
		if ((n > 0) && (dist2(x, &p[2 * (n - 1)]) <= 1e-9 * b->r)) continue;
		p[2 * n] = x[0];
		p[(2 * n) + 1] = x[1];
		n++;
	}
	while ((n > 1) && (dist2(p, &p[2 * (n - 1)]) <= 1e-9 * b->r)) n--;
	if (n < 3) return "mpath : at least 3 points are required";
	b->npoly = n;
	for (int i = 0; i < n; i++) {
		const double *x = &p[2 * i], *y = &p[2 * ((i + 1) % n)];
		a += 0.5 * (((x[0] - lo[0]) * (y[1] - lo[1])) - ((x[1] - lo[1]) * (y[0] - lo[0])));
	}
	for (int i = 0; (a < 0) && (i < n / 2); i++) {
		for (int k = 0; k < 2; k++) {
			const double t = p[(2 * i) + k];
			p[(2 * i) + k] = p[(2 * (n - 1 - i)) + k];
			p[(2 * (n - 1 - i)) + k] = t;
		}
	}
	for (int k = 0; k < 3; k++) {
		b->c1[k] += (0.5 * (lo[0] + hi[0]) * b->ax[0][k]) + (0.5 * (lo[1] + hi[1]) * b->ax[1][k]);
		b->c2[k] = b->c1[k] + (b->thick * b->ax[2][k]);
	}
	for (int i = 0; i < 2 * n; i++) p[i] -= 0.5 * (lo[i % 2] + hi[i % 2]);
	b->area = fabs(a);
	// 折り返しと、離れた辺どうしの接触・交差・狭すぎるすき間
	for (int i = 0; i < n; i++) {
		const double *x = &p[2 * i], *y = &p[2 * ((i + 1) % n)], *z = &p[2 * ((i + 2) % n)];
		const double c = ((y[0] - x[0]) * (z[0] - y[0])) + ((y[1] - x[1]) * (z[1] - y[1]));
		if ((c < 0) && (fabs(orient(x, y, z)) <= 1e-2 * fabs(c))) return "mpath : the outline turns back on itself";
		for (int j = i + 2; j < n; j++) {
			const double *u = &p[2 * j], *v = &p[2 * ((j + 1) % n)];
			if ((j + 1) % n == i) continue;
			if ((orient(x, y, u) * orient(x, y, v) < 0) && (orient(u, v, x) * orient(u, v, y) < 0)) return "mpath : the outline crosses itself";
			const double g = fmin(fmin(seg_dist(x, u, v), seg_dist(y, u, v)), fmin(seg_dist(u, x, y), seg_dist(v, x, y)));
			if (g < 1e-4 * b->r) return "mpath : two edges of the outline touch or are closer than 1e-4 x the half diagonal";
		}
	}
	return NULL;
}

// 平均の幅 = 2 x 面積 / 周長 (細長い帯なら帯の幅)
double prism_width(const dbody_t *b)
{
	double l = 0;
	for (int i = 0; i < b->npoly; i++) l += dist2(&b->poly[2 * i], &b->poly[2 * ((i + 1) % b->npoly)]);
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

/*
端面の三角形分割。境界の点は反時計回りに *nb 個 (x の先頭)、三角形は *nt 個。x と v は呼んだ側が解放する
戻り値 : 0 = 成功、1 = メモリ不足、2 = 細かすぎる、3 = 分割できない
*/
int prism_mesh(const dbody_t *b, int *nb, int *nt, double **x, int **v)
{
	const int n = b->npoly;
	const double *p = b->poly, h = b->h;
	double per = 0;
	for (int i = 0; i < n; i++) per += ceil(dist2(&p[2 * i], &p[2 * ((i + 1) % n)]) / h) + 2;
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
	int *id = (int *)malloc((size_t)2 * n * sizeof(int)), ret = 1, m = 0;
	if ((t.x == NULL) || (t.v == NULL) || (t.n == NULL) || (id == NULL)) goto done;
	ret = 3;

	// 境界の点。id [n] = 外形の点の番号
	int *corner = &id[n];
	for (int i = 0; i < n; i++) {
		const double *a = &p[2 * ((i + n - 1) % n)], *c = &p[2 * i], *d = &p[2 * ((i + 1) % n)];
		const double o = orient(a, c, d), g = ((c[0] - a[0]) * (d[0] - c[0])) + ((c[1] - a[1]) * (d[1] - c[1]));
		corner[i] = fabs(atan2(o, g)) > PI / 9;
	}
	for (int i = 0; i < n; i++) {
		const double *a = &p[2 * i], *c = &p[2 * ((i + 1) % n)], l = dist2(a, c);
		const int e1 = corner[i], e2 = corner[(i + 1) % n];
		const int k = (int)fmax((e1 && e2) ? 2 : 1, ceil((l / h) - 1e-9));
		id[i] = t.np;
		for (int j = 0; j < k; j++) {
			const double s = (e1 && !e2) ? (l - rod_pos(1, k - j, k, l, 3 * h, 1)) : rod_pos(e2, j, k, l, 3 * h, !e1);
			for (int q = 0; q < 2; q++) t.x[(2 * t.np) + q] = a[q] + (s / l * (c[q] - a[q]));
			t.np++;
		}
	}
	*nb = t.np;
	// 角 (一直線でない点) だけで耳切りし、残りの点は境界の辺に入れる
	for (int i = 0; i < n; i++) {
		const double *a = &t.x[2 * id[(i + n - 1) % n]], *c = &t.x[2 * id[i]], *d = &t.x[2 * id[(i + 1) % n]];
		corner[i] = fabs(orient(a, c, d)) > 1e-9 * dist2(a, c) * dist2(c, d);
	}
	for (int i = 0; i < n; i++) {
		if (corner[i]) id[m++] = id[i];
	}
	if (m < 3) goto done;
	for (int i = 0; i < m; i++) corner[i] = id[i];
	if (ear_clip(&t, m, corner)) goto done;
	delaunay(&t);
	for (int i = 0; i < m; i++) {
		const int e = id[(i + 1) % m];
		for (int a = id[i], q = (a + 1) % *nb; q != e; a = q, q = (q + 1) % *nb) {
			if (split_edge(&t, a, e, q)) goto done;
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
	for (int i = 0; i < *nb + (nx * ny); i++) {
		double y[2], s = h;
		if (i < *nb) {
			const double *a = &t.x[2 * i], *c = &t.x[2 * ((i + 1) % *nb)];
			s = dist2(a, c);
			y[0] = (0.5 * (a[0] + c[0])) - (c60 * (c[1] - a[1]));
			y[1] = (0.5 * (a[1] + c[1])) + (c60 * (c[0] - a[0]));
		}
		else {
			const int k = i - *nb, r = k / nx;
			y[0] = x0 + (hx * ((k % nx) + ((r % 2) ? 0.5 : 0)));
			y[1] = y0 + (hx * c60 * r);
		}
		if (!poly_has(*nb, t.x, y)) continue;
		int ok = 1;
		for (int k = 0; ok && (k < *nb); k++) ok = seg_dist(y, &t.x[2 * k], &t.x[2 * ((k + 1) % *nb)]) > 0.6 * s;
		for (int k = *nb; ok && (k < t.np); k++) ok = dist2(y, &t.x[2 * k]) > 0.7 * s;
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
		const double o = orient(&t.x[2 * t.v[3 * a]], &t.x[2 * t.v[(3 * a) + 1]], &t.x[2 * t.v[(3 * a) + 2]]);
		if (o <= 0) goto done;
		sum += 0.5 * o;
	}
	if ((t.nt != (2 * t.np) - 2 - *nb) || (fabs(sum - b->area) > 1e-9 * b->area)) goto done;
	*nt = t.nt;
	*x = t.x;
	*v = t.v;
	t.x = NULL;
	t.v = NULL;
	ret = 0;
done:
	free(t.x);
	free(t.v);
	free(t.n);
	free(id);
	return ret;
}
