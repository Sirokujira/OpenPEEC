/*
wire.c

導体形状の分割 (幾何段)
- 線導体 (wire / bar) : 区間に分割する。電荷セルは各区間の半分。
- 面導体 (plate)      : 格子点にノードを置き、隣接ノード間を電流セル
                        (幅 = 双対格子の横幅をもつリボン)、各ノードの
                        双対矩形を電荷セルとする (標準的な面 PEEC)。
- パネル (quad / disk) : 構造格子 (双一次四辺形 / 極座標) で分割する。
                        plate と同じ双対構成の一般化 : 格子点にノードを
                        置き、格子線に沿う枝の電流セルは隣の格子中線まで
                        の帯 (一般四辺形)、電荷セルは格子点まわりの双対
                        多角形 (辺中点とセル中心を巡る環)。どちらも面を
                        重複なく張り、矩形格子では plate のセルに一致する。
- 地板の面に載ったブリックの節点は接地 (ノード 0) とし、面上の電荷セルと面に
  沿う枝は作らない。面内に寝た面導体は地板の一部とみなす (gp_on / ground_id)。
- node = で束縛された座標を種として、端点/格子点/メッシュ頂点を nodetol
  以内で照合し、一致しない点には maxid+1 から決定的に自動採番する
  (ファイル記載順)。
*/

#include "peec.h"

static double dotn(const double *a, const double *b)
{
	return (a[0] * b[0]) + (a[1] * b[1]) + (a[2] * b[2]);
}

static double dist3(const double *a, const double *b)
{
	const double dx = a[0] - b[0];
	const double dy = a[1] - b[1];
	const double dz = a[2] - b[2];
	return sqrt((dx * dx) + (dy * dy) + (dz * dz));
}

static double norm3(const double *a)
{
	return sqrt((a[0] * a[0]) + (a[1] * a[1]) + (a[2] * a[2]));
}

// ノード表から nodetol 以内の点を探す (先に登録されたものが優先)
static int find_gnode(const peec_t *p, const double *x)
{
	for (int i = 0; i < p->ngnode; i++) {
		if (dist3(&p->gxyz[3 * i], x) <= p->nodetol) return i;
	}
	return -1;
}

static void add_gnode(peec_t *p, int id, const double *x)
{
	p->gid[p->ngnode] = id;
	p->guse[p->ngnode] = 0;
	for (int k = 0; k < 3; k++) {
		p->gxyz[3 * p->ngnode + k] = x[k];
	}
	p->ngnode++;
}

// 座標 x のノード id を得る (無ければ自動採番)
static int node_at(peec_t *p, const double *x, int *autoid)
{
	const int found = find_gnode(p, x);
	if (found >= 0) {
		p->guse[found] = 1;
		return p->gid[found];
	}

	const int id = ++(*autoid);
	add_gnode(p, id, x);
	p->guse[p->ngnode - 1] = 1;

	return id;
}

// 点 x が載っている地板の集合 (ビット k = 面 k、平行な 2 枚目はビット 3)。
// 特異になるのは鏡像と重なるときだけなので、見るのは座標の丸めだけ : nodetol を大きくしても、浮いた導体は接地しない
static int gp_on(const peec_t *p, const double *x)
{
	const double tol = fmin(p->nodetol, 1e-8);
	int m = 0;
	if (!p->gp) return 0;
	for (int k = 0; k < p->ngp; k++) {
		const double h = x[p->gpax[k]] - p->gpc[k];
		if (fabs(h) <= tol) m |= 1 << k;
		if ((k == p->gppair) && (fabs(h - p->gpd) <= tol)) m |= 8;
	}
	for (int k = 0; (p->ngimg > 0) && (k < p->ngo); k++) {
		if (fabs(dotn(p->gon[k], x) - p->gon[k][3]) <= tol) m |= 1 << k;
	}
	return m;
}

static void sub_id(int *id, int from)
{
	if (*id == from) *id = 0;
}

// 節点 id を接地する : 素子・ポート・作成済みのセルが指す id を 0 に書き換える
static void ground_id(peec_t *p, int id, FILE *fp_log)
{
	if (id == 0) return;
	if (id <= p->maxid) fprintf(fp_log, "node %d is on the ground plane : connected to node 0\n", id);
	for (int i = 0; i < p->nres; i++) {
		sub_id(&p->res[i].n1, id);
		sub_id(&p->res[i].n2, id);
	}
	for (int i = 0; i < p->ncap; i++) {
		sub_id(&p->cap[i].n1, id);
		sub_id(&p->cap[i].n2, id);
	}
	for (int i = 0; i < p->nind; i++) {
		sub_id(&p->ind[i].n1, id);
		sub_id(&p->ind[i].n2, id);
	}
	for (int i = 0; i < p->nsrc; i++) {
		sub_id(&p->src[i].n1, id);
		sub_id(&p->src[i].n2, id);
	}
	for (int i = 0; i < p->ntl; i++) {
		sub_id(&p->tl[i].n1, id);
		sub_id(&p->tl[i].n2, id);
		sub_id(&p->tl[i].n3, id);
		sub_id(&p->tl[i].n4, id);
	}
	for (int b = 0; b < p->nsb; b++) {
		for (int i = 0; i < 2 * p->sb[b].np; i++) sub_id(&p->sb[b].node[i], id);
	}
	for (int b = 0; b < p->nml; b++) {
		for (int i = 0; i < (2 * p->ml[b].n) + 2; i++) sub_id(&p->ml[b].node[i], id);
	}
	for (int i = 0; i < p->nport; i++) {
		sub_id(&p->port[i].n1, id);
		sub_id(&p->port[i].n2, id);
	}
	for (int i = 0; i < p->nseg; i++) {
		sub_id(&p->seg[i].n1, id);
		sub_id(&p->seg[i].n2, id);
	}
	for (int i = 0; i < p->nchg; i++) sub_id(&p->chgnode[i], id);
	for (int i = 0; i < p->ngnode; i++) sub_id(&p->gid[i], id);
}

// 節点 id がポート・電源で地板 (ノード 0) と結ばれた給電点か : 接地すると給電が短絡されるので残す
static int fed(const peec_t *p, int id)
{
	for (int i = 0; i < p->nport; i++) {
		if (((p->port[i].n1 == id) && (p->port[i].n2 == 0)) || ((p->port[i].n2 == id) && (p->port[i].n1 == 0))) return 1;
	}
	for (int i = 0; i < p->nsrc; i++) {
		if (((p->src[i].n1 == id) && (p->src[i].n2 == 0)) || ((p->src[i].n2 == id) && (p->src[i].n1 == 0))) return 1;
	}
	return 0;
}

// 面導体の格子点 x が地板の面内 (容量性 PEEC のときだけ使う) : そこにある節点を接地して 0 を返す
static int ground_at(peec_t *p, const double *x, FILE *fp_log)
{
	const int g = find_gnode(p, x);
	if (g < 0) add_gnode(p, 0, x);
	else if (!fed(p, p->gid[g])) ground_id(p, p->gid[g], fp_log);
	return 0;
}

// 地板に載ったブリックの格子点 x : 導体が使っている節点 (地板とのすき間の給電点など) はそのまま残す
static int diel_ground(peec_t *p, const double *x, FILE *fp_log)
{
	const int g = find_gnode(p, x);
	const int id = (g >= 0) ? p->gid[g] : 0;
	if (id == 0) return 0;
	int cond = fed(p, id);
	for (int i = 0; (i < p->nseg) && !cond; i++) {
		cond = !p->seg[i].diel && ((p->seg[i].n1 == id) || (p->seg[i].n2 == id));
	}
	if (!cond) ground_id(p, id, fp_log);
	return 0;
}

// 誘電体の体積セル (枝) を追加する。断面 wid x thk、横方向 wv。
// 枝の直列インピーダンスは過剰容量 1/(jw C_e) (mna.c が diel を見て入れる)。
static void diel_seg(peec_t *p, const double *x1, const double *x2, int n1, int n2,
	const double *wv, double wid, double thk, const diel_t *dl)
{
	seg_t *s = &p->seg[p->nseg];
	memset(s, 0, sizeof(seg_t));
	s->shape = SHAPE_PLATE;
	s->vol = 1;
	s->diel = 1;
	s->n1 = n1;
	s->n2 = n2;
	for (int c = 0; c < 3; c++) {
		s->x1[c] = x1[c];
		s->x2[c] = x2[c];
		s->wv[c] = wv[c];
	}
	s->len = dist3(x1, x2);
	s->wid = wid;
	s->thick = thk;
	s->width = wid;
	s->area = wid * thk;
	s->perim = 2 * (wid + thk);
	s->aL = 0.2235 * (wid + thk);
	s->aP = 0.25 * (wid + thk);
	s->sigma = 0;
	s->res = 0;
	// 複素比誘電率 epsr* の過剰分 (epsr* - 1) を枝に載せる。
	// 非分散は事前計算 (cexc / gexc)、分散 (dl->npole > 0 : Debye / Lorentz) は mna.c が
	// 幾何係数 gfac と材料の極から周波数ごとに Y を組む。極はセルではなく
	// 材料が持つので、セルは索引だけ覚える (セル数に比例して増やさない)。
	s->cexc = EPS0 * (dl->epsr - 1) * s->area / s->len;
	s->gexc = EPS0 * dl->epsr * dl->tand * s->area / s->len;
	s->gfac = EPS0 * s->area / s->len;
	s->didx = (int)(dl - p->diel);
	p->nseg++;
}

// 電荷セルを追加する (軸 x1->x2、幅 wid、横方向 wv)
static void add_chg(peec_t *p, int node, const double *x1, const double *x2,
	double wid, const double *wv, const seg_t *proto)
{
	seg_t *c = &p->chg[p->nchg];
	*c = *proto;
	for (int k = 0; k < 3; k++) {
		c->x1[k] = x1[k];
		c->x2[k] = x2[k];
		c->wv[k] = (wv != NULL) ? wv[k] : 0;
	}
	c->len = dist3(x1, x2);
	c->wid = wid;
	p->chgnode[p->nchg] = node;
	p->nchg++;
}

// ── パネル (quad / disk) : 構造格子のヘルパ ─────────────────────
// 格子点座標。quad は双一次写像、disk は極格子 (i = 0 は中心の 1 点)。
static void panel_node(const panel_t *pa, int i, int j, double *x)
{
	if (pa->kind == PANEL_QUAD) {
		// grading = 1 : パラメータ空間の余弦分布で縁にセルを寄せる。
		// セル・双対セルはすべて格子点座標から導かれるので、これだけで
		// 幅・面積・DC 抵抗のすべてが非一様格子に整合する。
		const double u = pa->grading
			? (0.5 * (1 - cos(PI * i / pa->ndiva)))
			: ((double)i / pa->ndiva);
		const double v = pa->grading
			? (0.5 * (1 - cos(PI * j / pa->ndivb)))
			: ((double)j / pa->ndivb);
		for (int c = 0; c < 3; c++) {
			x[c] = ((1 - u) * (1 - v) * pa->v[c])
			     + (u * (1 - v) * pa->v[3 + c])
			     + (u * v * pa->v[6 + c])
			     + ((1 - u) * v * pa->v[9 + c]);
		}
		return;
	}

	// disk : i = リング (0 = 中心)、j = セクタ (mod nsec)
	if (i == 0) {
		for (int c = 0; c < 3; c++) {
			x[c] = pa->org[c];
		}
		return;
	}
	// 面内直交軸 : 法線と最も遠い座標軸から作る (決定的)
	double nn[3], ax[3] = {0, 0, 0}, u[3], v[3];
	const double nl = norm3(pa->nrm);
	for (int c = 0; c < 3; c++) {
		nn[c] = pa->nrm[c] / nl;
	}
	int imin = 0;
	if (fabs(nn[1]) < fabs(nn[imin])) imin = 1;
	if (fabs(nn[2]) < fabs(nn[imin])) imin = 2;
	ax[imin] = 1;
	u[0] = (ax[1] * nn[2]) - (ax[2] * nn[1]);
	u[1] = (ax[2] * nn[0]) - (ax[0] * nn[2]);
	u[2] = (ax[0] * nn[1]) - (ax[1] * nn[0]);
	const double ul = norm3(u);
	v[0] = ((nn[1] * u[2]) - (nn[2] * u[1])) / ul;
	v[1] = ((nn[2] * u[0]) - (nn[0] * u[2])) / ul;
	v[2] = ((nn[0] * u[1]) - (nn[1] * u[0])) / ul;
	// grading = 1 : 正弦分布でリングを外周 (電荷の縁特異性側) に寄せる
	const double r = pa->grading
		? (pa->radius * sin(0.5 * PI * i / pa->ndiva))
		: (pa->radius * i / pa->ndiva);
	const int jm = ((j % pa->ndivb) + pa->ndivb) % pa->ndivb;
	const double th = 2 * PI * jm / pa->ndivb;
	for (int c = 0; c < 3; c++) {
		x[c] = pa->org[c] + (r * cos(th) * u[c] / ul) + (r * sin(th) * v[c]);
	}
}

// 格子点 (i,j) が存在するか (disk の j は周期的)
static int panel_has(const panel_t *pa, int i, int j)
{
	if (i < 0) return 0;
	if (pa->kind == PANEL_QUAD) {
		return (i <= pa->ndiva) && (j >= 0) && (j <= pa->ndivb);
	}
	return (i <= pa->ndiva);                  // j は mod nsec で常に存在
}

// 格子セル (i+1/2, j+1/2) の中心 (4 隅の平均。disk の i = 0 は中心が重複)
static void panel_cellcen(const panel_t *pa, int i, int j, double *x)
{
	double a[3], b[3], c[3], d[3];
	panel_node(pa, i, j, a);
	panel_node(pa, i + 1, j, b);
	panel_node(pa, i + 1, j + 1, c);
	panel_node(pa, i, j + 1, d);
	for (int k = 0; k < 3; k++) {
		x[k] = 0.25 * (a[k] + b[k] + c[k] + d[k]);
	}
}

static void midp(const double *a, const double *b, double *m)
{
	for (int k = 0; k < 3; k++) {
		m[k] = 0.5 * (a[k] + b[k]);
	}
}

// 電流セル (格子線 (i1,j1)-(i2,j2) の枝) を追加する。
// 帯は隣の格子中線まで : 4 隅は隣接ノードとの中点 (境界はノード自身)。
static void panel_seg(peec_t *p, const panel_t *pa, int n1, int n2,
	int i1, int j1, int i2, int j2)
{
	seg_t *s = &p->seg[p->nseg];
	memset(s, 0, sizeof(seg_t));
	s->shape = SHAPE_POLY;
	s->n1 = n1;
	s->n2 = n2;
	panel_node(pa, i1, j1, s->x1);
	panel_node(pa, i2, j2, s->x2);
	s->len = dist3(s->x1, s->x2);

	// 横方向の隣接格子点 (進行方向と直交する側)
	const int di = j2 - j1;                   // 横方向 = (dj, di) を入れ替えた向き
	const int dj = i2 - i1;
	double q[3];
	int n = 0;
	// マイナス側 : [mid(x1,横-), mid(x2,横-)]、無ければ [x1, x2]
	if (panel_has(pa, i1 - di, j1 - dj) && panel_has(pa, i2 - di, j2 - dj)) {
		panel_node(pa, i1 - di, j1 - dj, q);
		midp(s->x1, q, &s->pv[3 * n]);
		n++;
		panel_node(pa, i2 - di, j2 - dj, q);
		midp(s->x2, q, &s->pv[3 * n]);
		n++;
	}
	else {
		memcpy(&s->pv[3 * n], s->x1, 3 * sizeof(double));
		n++;
		memcpy(&s->pv[3 * n], s->x2, 3 * sizeof(double));
		n++;
	}
	// プラス側 (逆順で環を閉じる)
	if (panel_has(pa, i2 + di, j2 + dj) && panel_has(pa, i1 + di, j1 + dj)) {
		panel_node(pa, i2 + di, j2 + dj, q);
		midp(s->x2, q, &s->pv[3 * n]);
		n++;
		panel_node(pa, i1 + di, j1 + dj, q);
		midp(s->x1, q, &s->pv[3 * n]);
		n++;
	}
	else {
		memcpy(&s->pv[3 * n], s->x2, 3 * sizeof(double));
		n++;
		memcpy(&s->pv[3 * n], s->x1, 3 * sizeof(double));
		n++;
	}
	s->npv = n;
	memcpy(s->papex, &s->pv[0], 3 * sizeof(double));

	const double area = poly_area(s);
	s->wid = area / s->len;                   // 平均幅 (面積/長さ)
	s->thick = pa->thick;
	s->sigma = pa->sigma;
	s->area = s->wid * pa->thick;
	s->perim = 2 * (s->wid + pa->thick);
	s->width = s->wid;
	s->aL = 0.2235 * (s->wid + pa->thick);
	s->aP = 0.25 * (s->wid + pa->thick);
	s->res = (pa->sigma > 0) ? s->len / (pa->sigma * s->area) : 0;

	// 厚み方向の分割 (ndivt >= 2) : セルを法線方向に nt 層重ね、どの層も同じ
	// 両端ノードを共有する (plate の層と同じ VFI 近似)。各層は厚さ t/nt の
	// 体積セル (vol = 1 : 表皮効果の合成式は使わず、厚み方向の再配分は Lp が
	// 解く)。結合は多角形の幾何二重積分 (polygon.c は面外の点も閉形式で扱う)。
	const int nt = (pa->ndivt > 1) ? pa->ndivt : 1;
	if (nt == 1) {
		p->nseg++;
		return;
	}
	double nv[3];
	if (pa->kind == PANEL_QUAD) {
		double e1[3], e2[3];
		for (int c = 0; c < 3; c++) {
			e1[c] = pa->v[3 + c] - pa->v[c];
			e2[c] = pa->v[9 + c] - pa->v[c];
		}
		nv[0] = (e1[1] * e2[2]) - (e1[2] * e2[1]);
		nv[1] = (e1[2] * e2[0]) - (e1[0] * e2[2]);
		nv[2] = (e1[0] * e2[1]) - (e1[1] * e2[0]);
	}
	else {
		for (int c = 0; c < 3; c++) nv[c] = pa->nrm[c];
	}
	const double nl = norm3(nv);
	for (int c = 0; c < 3; c++) nv[c] /= nl;
	const seg_t base = *s;
	const double tl = pa->thick / nt;
	for (int it = 0; it < nt; it++) {
		seg_t *v = &p->seg[p->nseg];
		*v = base;
		const double off = (-0.5 * pa->thick) + ((it + 0.5) * tl);
		for (int c = 0; c < 3; c++) {
			v->x1[c] += off * nv[c];
			v->x2[c] += off * nv[c];
			v->papex[c] += off * nv[c];
			for (int k = 0; k < v->npv; k++) {
				v->pv[(3 * k) + c] += off * nv[c];
			}
		}
		v->vol = 1;
		v->thick = tl;
		v->area = v->wid * tl;
		v->perim = 2 * (v->wid + tl);
		v->aL = 0.2235 * (v->wid + tl);
		v->aP = 0.25 * (v->wid + tl);
		v->res = (pa->sigma > 0) ? v->len / (pa->sigma * v->area) : 0;
		p->nseg++;
	}
}

// 電荷セル (格子点 (i,j) の双対多角形) を追加する。
// 環は E -> NE -> N -> NW -> W -> SW -> S -> SE (辺中点とセル中心が交互)。
// 境界で欠ける区間には格子点自身を 1 度だけ挿入する (plate の端/隅の
// 半分/1/4 双対矩形と同じ扱い)。
static void panel_chg(peec_t *p, const panel_t *pa, int node, int i, int j)
{
	seg_t *c = &p->chg[p->nchg];
	memset(c, 0, sizeof(seg_t));
	c->shape = SHAPE_POLY;
	double v0[3], q[3];
	panel_node(pa, i, j, v0);

	// 巡回順の 8 要素 : (向き, セルか中点か)
	const int dirs[8][2] = {
		{0, 1}, {1, 1}, {1, 0}, {1, -1}, {0, -1}, {-1, -1}, {-1, 0}, {-1, 1}};
	int n = 0;
	int gap = 0;
	for (int k = 0; k < 8; k++) {
		const int di = dirs[k][0];
		const int dj = dirs[k][1];
		int ok;
		if ((di != 0) && (dj != 0)) {
			// 斜め = 格子セル (i..i+1, j..j+1) の中心
			const int ci = (di > 0) ? i : (i - 1);
			const int cj = (dj > 0) ? j : (j - 1);
			ok = panel_has(pa, ci, cj) && panel_has(pa, ci + 1, cj + 1);
			if (ok) {
				panel_cellcen(pa, ci, cj, q);
			}
		}
		else {
			ok = panel_has(pa, i + di, j + dj);
			if (ok) {
				panel_node(pa, i + di, j + dj, q);
				midp(v0, q, q);
			}
		}
		if (ok) {
			memcpy(&c->pv[3 * n], q, 3 * sizeof(double));
			n++;
		}
		else if (!gap) {
			// 欠けた区間 (境界) : 格子点自身を挿入
			memcpy(&c->pv[3 * n], v0, 3 * sizeof(double));
			n++;
			gap = 1;
		}
	}
	c->npv = n;
	memcpy(c->papex, v0, 3 * sizeof(double));
	memcpy(c->x1, v0, 3 * sizeof(double));
	memcpy(c->x2, v0, 3 * sizeof(double));

	const double area = poly_area(c);
	c->len = sqrt(area);                      // len x wid = 面積
	c->wid = sqrt(area);
	c->thick = pa->thick;
	c->sigma = pa->sigma;
	c->aP = 0.25 * (c->wid + pa->thick);
	p->chgnode[p->nchg] = node;
	p->nchg++;
}

// 双対格子の幅とオフセット (端の行/列は幅が半分で中心が内側へずれる)
static double dualw(int i, int n, double h)
{
	return ((i == 0) || (i == n)) ? (0.5 * h) : h;
}

static double dualo(int i, int n, double h)
{
	return (i == 0) ? (0.25 * h) : (i == n) ? (-0.25 * h) : 0;
}

/*
向かい合う導体のセルが間隔に対して粗すぎるときに警告する (値は変えない)

セルの中では電流が一様なので、向かい側に逆向きの電流を写せないと、その差の磁界のエネルギーが残って L が大きく出る。
  - 細い配線の下の広いセル (幅の一部しか覆われていない) : 帰りの電流が配線の下に集まれない。間隔がセル幅の 0.1 倍で
    約 1.3〜1.4 倍、0.05 倍で約 1.7〜2 倍、0.02 倍で約 3〜4 倍 (測定値)
  - セルの境界がずれている面どうし : 流れが一様でないところだけ効く。間隔がセルの 0.01 倍で数割から 2 倍
粗いセルを細かいセルがちょうど覆っていれば電流を写せるので数えない。誘電体セルと、電流の向きが直交する組は見ない。
*/
#define MESH_COVER 0.15               // 一部しか覆われていないセル : 間隔 / 幅がこれ未満
#define MESH_SHIFT 0.05               // 境界がずれた組 : 間隔 / 寸法がこれ未満
#define MESH_OFF   0.1                // はみ出しがセル寸法のこの割合以下なら、そろっているとみなす

// 面セルの軸 t、横方向 w、法線 n (多角形セルは wv を持たないので頂点から求める)
static void face_frame(const seg_t *s, double t[3], double w[3], double n[3])
{
	for (int k = 0; k < 3; k++) {
		t[k] = (s->x2[k] - s->x1[k]) / s->len;
		w[k] = s->wv[k];
		n[k] = 0;
	}
	if (s->npv > 0) {
		for (int i = 0; i < s->npv; i++) {
			const double *u = &s->pv[3 * i], *v = &s->pv[3 * ((i + 1) % s->npv)];
			for (int k = 0; k < 3; k++) {
				const int a = (k + 1) % 3, b = (k + 2) % 3;
				n[k] += ((u[a] - s->pv[a]) * (v[b] - s->pv[b])) - ((u[b] - s->pv[b]) * (v[a] - s->pv[a]));
			}
		}
		const double h = sqrt((n[0] * n[0]) + (n[1] * n[1]) + (n[2] * n[2]));
		for (int k = 0; k < 3; k++) n[k] /= h;
		for (int k = 0; k < 3; k++) w[k] = (n[(k + 1) % 3] * t[(k + 2) % 3]) - (n[(k + 2) % 3] * t[(k + 1) % 3]);
	}
	else {
		for (int k = 0; k < 3; k++) n[k] = (t[(k + 1) % 3] * w[(k + 2) % 3]) - (t[(k + 2) % 3] * w[(k + 1) % 3]);
	}
}

// セルの四隅 (多角形セルは頂点) を軸 u に射影した範囲 [r[0], r[1]]。o は原点
static void extent(const seg_t *s, const double *u, const double *o, double r[2])
{
	r[0] = +1e300;
	r[1] = -1e300;
	const int n = (s->npv > 0) ? s->npv : 4;
	for (int i = 0; i < n; i++) {
		double v = 0;
		for (int k = 0; k < 3; k++) {
			const double x = (s->npv > 0) ? s->pv[(3 * i) + k]
				: (((i & 1) ? s->x2[k] : s->x1[k]) + ((s->wid > 0) ? (((i & 2) ? 0.5 : -0.5) * s->wid * s->wv[k]) : 0));
			v += (x - o[k]) * u[k];
		}
		r[0] = fmin(r[0], v);
		r[1] = fmax(r[1], v);
	}
}

// 2 つの範囲の重なり。*cross = 互いにはみ出す
static double lap(const double *a, const double *b, int *cross)
{
	const double la = a[1] - a[0], lb = b[1] - b[0], w = fmin(a[1], b[1]) - fmax(a[0], b[0]);
	const double tol = MESH_OFF * fmax(la, lb);
	*cross = (la - w > tol) && (lb - w > tol);
	return w;
}

static void mesh_warn(const peec_t *p, FILE *fp_log)
{
	int nbad = 0, bi = 0, bj = 0;
	double best = 0, bgap = 0, bsize = 0;
	// 中心と寸法だけを詰めて並べる (組の大半はここだけ読んで捨てる)
	double *cs = (double *)malloc((size_t)((p->nseg > 0) ? p->nseg : 1) * 4 * sizeof(double));
	if (cs == NULL) return;
	for (int i = 0; i < p->nseg; i++) {
		const seg_t *s = &p->seg[i];
		for (int k = 0; k < 3; k++) cs[(4 * (size_t)i) + k] = 0.5 * (s->x1[k] + s->x2[k]);
		cs[(4 * (size_t)i) + 3] = s->diel ? -1 : (2 * fmax(s->len, s->wid));
	}
	for (int i = 0; i < p->nseg; i++) {
		const seg_t *a = &p->seg[i];
		if (!(a->wid > 0) || a->diel) continue;
		double t[3], wa3[3], n[3];
		face_frame(a, t, wa3, n);
		double al[2], aw[2];
		extent(a, t, a->x1, al);
		extent(a, wa3, a->x1, aw);
		const double la = al[1] - al[0], wa = aw[1] - aw[0];
		double cover = 0, gmin = 0;   // 覆われた面積の割合、覆うセルまでの最短の間隔
		int jmin = -1;
		for (int j = 0; j < p->nseg; j++) {
			const double *cj = &cs[4 * (size_t)j];
			if ((j == i) || (cj[3] < 0)) continue;
			double d[3];
			for (int k = 0; k < 3; k++) d[k] = cj[k] - cs[(4 * (size_t)i) + k];
			const double big = fmax(fmax(la, wa), cj[3]);
			// セルの広がりは中心から寸法の 2 倍以内
			if ((d[0] * d[0]) + (d[1] * d[1]) + (d[2] * d[2]) > 4 * big * big) continue;
			const double g = fabs((d[0] * n[0]) + (d[1] * n[1]) + (d[2] * n[2]));
			if (!(g < MESH_COVER * big) || (g <= 1e-9 * big)) continue;
			const seg_t *b = &p->seg[j];
			// 面が平行で、電流の向きが近い組だけ
			double tb[3], wb[3], nb[3], tt = 0, tn = 0, nn = 0;
			face_frame(b, tb, wb, nb);
			for (int k = 0; k < 3; k++) {
				tt += t[k] * tb[k];
				tn += n[k] * tb[k];
				nn += n[k] * nb[k];
			}
			if ((fabs(tt) < 0.7) || (fabs(tn) > 0.01) || ((b->wid > 0) && (fabs(nn) < 0.9999))) continue;
			int cl, cw;
			double bl[2], bw[2];
			extent(b, t, a->x1, bl);
			extent(b, wa3, a->x1, bw);
			const double hl = fmax(la, bl[1] - bl[0]), hw = fmax(wa, bw[1] - bw[0]);
			const double ol = lap(al, bl, &cl);
			const double ow = lap(aw, bw, &cw);
			// 隣のセル (端が接するだけ、丸めで 0 を少し超える) は除く。細線 (wid = 0) は幅の中にあれば数える
			if ((ol <= MESH_OFF * fmin(la, bl[1] - bl[0])) || (ow < -1e-6 * hw)
			    || ((b->wid > 0) && (ow <= MESH_OFF * fmin(wa, bw[1] - bw[0])))) continue;
			cover += (ol * fmax(ow, 0)) / (la * wa);
			if ((jmin < 0) || (g < gmin)) {
				gmin = g;
				jmin = j;
			}
			const double s = fmax(cl ? hl : 0, (cw && (b->wid > 0)) ? hw : 0);
			if ((j > i) && (g < MESH_SHIFT * s)) {
				nbad++;
				if (s / g > best) {
					best = s / g;
					bi = i;
					bj = j;
					bgap = g;
					bsize = s;
				}
			}
		}
		if ((jmin >= 0) && (cover < 1 - MESH_OFF) && (gmin < MESH_COVER * wa)) {
			nbad++;
			if (wa / gmin > best) {
				best = wa / gmin;
				bi = i;
				bj = jmin;
				bgap = gmin;
				bsize = wa;
			}
		}
	}
	free(cs);
	if (nbad == 0) return;
	for (int k = 0; k < 2; k++) {
		fprintf(k ? fp_log : stdout, "*** warning : %d conductor cells are too coarse for the gap to the facing conductor and do not match its cells "
			"(worst : cells %d and %d, gap %.3g m, size %.3g m); L may be too large. Use cells below 5 x gap there, or the same divisions on both sides\n",
			nbad, bi, bj, bgap, bsize);
	}
}

int wire_build(peec_t *p, FILE *fp_log)
{
	if ((p->nwire <= 0) && (p->nplate <= 0) && (p->npanel <= 0) && (p->ndiel <= 0)) return 0;

	// 上限の見積り
	// (個々の分割数が上限内でも積は int をあふれるので double で数える)
	double npoint = p->nnodexyz;
	double nseg = 0;
	double nchg = 0;
	for (int i = 0; i < p->nwire; i++) {
		const wire_t *w = &p->wire[i];
		// 丸線の断面分割は n x n 格子の部分集合なので n^2 を上限にする
		const double nsub = (w->shape == SHAPE_BAR)
			? (((w->ndivw > 1) ? (double)w->ndivw : 1) * ((w->ndivt > 1) ? w->ndivt : 1))
			: ((w->ndivw > 1) ? ((double)w->ndivw * w->ndivw) : 1);
		npoint += w->ndiv + 1.0;
		nseg += w->ndiv * nsub;
		nchg += 2.0 * w->ndiv;
	}
	for (int i = 0; i < p->nplate; i++) {
		const double na = p->plate[i].ndiva;
		const double nb = p->plate[i].ndivb;
		const double nt = (p->plate[i].ndivt > 1) ? p->plate[i].ndivt : 1;
		npoint += (na + 1) * (nb + 1);
		nseg += nt * ((na * (nb + 1)) + ((na + 1) * nb));
		nchg += (na + 1) * (nb + 1);
	}
	for (int i = 0; i < p->npanel; i++) {
		const double na = p->panel[i].ndiva;
		const double nb = p->panel[i].ndivb;
		const double nt = (p->panel[i].ndivt > 1) ? p->panel[i].ndivt : 1;
		if (p->panel[i].kind == PANEL_QUAD) {
			npoint += (na + 1) * (nb + 1);
			nseg += nt * ((na * (nb + 1)) + ((na + 1) * nb));
			nchg += (na + 1) * (nb + 1);
		}
		else {
			npoint += 1 + (na * nb);          // 中心 + nring x nsec
			nseg += nt * 2 * na * nb;         // 半径方向 + 周方向
			nchg += 1 + (na * nb);
		}
	}
	for (int i = 0; i < p->ndiel; i++) {
		const double na = p->diel[i].ndiva;
		const double nb = p->diel[i].ndivb;
		const double nt = p->diel[i].ndivt;
		npoint += (na + 1) * (nb + 1) * (nt + 1);
		nseg += (na * (nb + 1) * (nt + 1)) + ((na + 1) * nb * (nt + 1))
		      + ((na + 1) * (nb + 1) * nt);
		nchg += (na + 1) * (nb + 1) * (nt + 1);
	}
	if ((npoint > MAXCELL) || (nseg > MAXCELL) || (nchg > MAXCELL)) {
		printf("*** too many cells (%.3g nodes, %.3g current cells, %.3g charge cells)\n", npoint, nseg, nchg);
		return 1;
	}
	p->gid = (int *)malloc((size_t)npoint * sizeof(int));
	p->guse = (char *)malloc((size_t)npoint * sizeof(char));
	p->gxyz = (double *)malloc((size_t)npoint * 3 * sizeof(double));
	p->seg = (seg_t *)malloc((size_t)nseg * sizeof(seg_t));
	p->chg = (seg_t *)malloc((size_t)nchg * sizeof(seg_t));
	p->chgnode = (int *)malloc((size_t)nchg * sizeof(int));
	if ((p->gid == NULL) || (p->guse == NULL) || (p->gxyz == NULL) || (p->seg == NULL)
	 || (p->chg == NULL) || (p->chgnode == NULL)) {
		printf("%s\n", "*** memory allocation error (geometry)");
		return 1;
	}
	p->ngnode = 0;
	p->nseg = 0;
	p->nchg = 0;

	// 種 : node = の束縛座標 (重複束縛は警告して先勝ち)
	for (int i = 0; i < p->nnodexyz; i++) {
		const int found = find_gnode(p, &p->ncxyz[3 * i]);
		if (found >= 0) {
			fprintf(fp_log, "*** warning : node %d and node %d are within nodetol, node %d is used\n",
				p->gid[found], p->ncid[i], p->gid[found]);
			continue;
		}
		add_gnode(p, p->ncid[i], &p->ncxyz[3 * i]);
	}

	int autoid = p->maxid;

	// らせん (helix) の記録 : 終点座標は node = で繋ぐときに要るので全桁出す
	for (int i = 0; i < p->nhelix; i++) {
		const helix_t *h = &p->helix[i];
		fprintf(fp_log, "helix #%d : R = %.6g m, pitch = %.6g m, turns = %g, %d segments (wire #%d-#%d), length = %.9g m\n",
			i + 1, h->radius, h->pitch, h->turns, h->nseg, h->iwire + 1, h->iwire + h->nseg, h->len);
		fprintf(fp_log, "  start = (%.16g, %.16g, %.16g)", h->s[0], h->s[1], h->s[2]);
		if (h->nstart >= 0) fprintf(fp_log, " node %d", h->nstart);
		fprintf(fp_log, "\n  end   = (%.16g, %.16g, %.16g)", h->e[0], h->e[1], h->e[2]);
		if (h->nend >= 0) fprintf(fp_log, " node %d", h->nend);
		fprintf(fp_log, "\n");
	}

	// ── 線導体 (wire / bar) ──────────────────────────────────────
	for (int i = 0; i < p->nwire; i++) {
		const wire_t *w = &p->wire[i];
		const int ndiv = w->ndiv;
		int idprev = -1;
		for (int k = 0; k <= ndiv; k++) {
			double x[3];
			for (int c = 0; c < 3; c++) {
				x[c] = w->x1[c] + (w->x2[c] - w->x1[c]) * k / ndiv;
			}
			const int id = node_at(p, x, &autoid);
			if (k > 0) {
				seg_t full;
				seg_t *s = &full;
				memset(s, 0, sizeof(seg_t));
				s->n1 = idprev;
				s->n2 = id;
				for (int c = 0; c < 3; c++) {
					s->x1[c] = w->x1[c] + (w->x2[c] - w->x1[c]) * (k - 1) / ndiv;
					s->x2[c] = x[c];
				}
				s->len = dist3(s->x1, s->x2);
				s->shape = w->shape;
				s->radius = w->radius;
				s->width = w->width;
				s->thick = w->thick;
				s->sigma = w->sigma;
				s->wid = 0;
				if (w->shape == SHAPE_BAR) {
					// 角線 : 等価半径は幾何平均距離 (GMD) 近似
					//   インダクタンス : GMD = 0.2235 (w + t)  (Grover)
					//     -> Lp = (mu0 l/2pi)[ln(2l/(w+t)) + 0.5] を再現する
					//   容量 : 薄板 (t -> 0) の等価半径 w/4 を (w+t)/4 に拡張
					const double wt = w->width + w->thick;
					s->aL = 0.2235 * wt;
					s->aP = 0.25 * wt;
					s->area = w->width * w->thick;
					s->perim = 2 * wt;
				}
				else {
					s->aL = w->radius;
					s->aP = w->radius;
					s->area = PI * w->radius * w->radius;
					s->perim = 2 * PI * w->radius;
				}
				s->res = (w->sigma > 0) ? s->len / (w->sigma * s->area) : 0;

				// 電荷セル : 区間の半分ずつを両端ノードに与える
				double mid[3];
				for (int c = 0; c < 3; c++) {
					mid[c] = 0.5 * (s->x1[c] + s->x2[c]);
				}
				add_chg(p, s->n1, s->x1, mid, 0, NULL, s);
				p->chg[p->nchg - 1].nend = 0;
				add_chg(p, s->n2, mid, s->x2, 0, NULL, s);
				p->chg[p->nchg - 1].nend = 1;

				// bar の断面分割 : 区間を nw x nt の体積セル (矩形バー) の並列に置き換える。
				// どれも区間の両端ノードを共有する (面導体の層と同じ VFI 近似) ので、
				// 断面内の電流の再配分 (表皮効果・近接効果) は Lp (Hoer-Love) が解く。
				// 電荷セルは分割前の区間のまま (表面電荷の断面分布は扱わない)。
				const int nw = ((w->shape == SHAPE_BAR) && (w->ndivw > 1)) ? w->ndivw : 1;
				const int nt = ((w->shape == SHAPE_BAR) && (w->ndivt > 1)) ? w->ndivt : 1;
				// 丸線の断面分割 (ndivw = n >= 2) : n x n の正方格子のうち中心が円内の
				// セル (矩形バー) を残し、残ったセルの総面積が pi a^2 になるよう格子
				// 間隔を伸縮する (等面積の階段近似)。どのセルも区間の両端ノードを共有
				// する (bar と同じ VFI) ので DC 抵抗は len/(sigma pi a^2) に厳密に一致し、
				// 断面内の電流の再配分 (表皮効果・近接効果) は Lp (Hoer-Love) が解く。
				const int nr = ((w->shape == SHAPE_ROUND) && (w->ndivw > 1)) ? w->ndivw : 1;
				if (((nw * nt) == 1) && (nr == 1)) {
					p->seg[p->nseg++] = full;
				}
				else {
					// 局所枠 : 軸 t、幅 wv = z x t (水平)、軸が z と平行なら x、厚み nv = t x wv
					double t[3], wv[3], nv[3];
					for (int c = 0; c < 3; c++) {
						t[c] = (s->x2[c] - s->x1[c]) / s->len;
					}
					wv[0] = -t[1];
					wv[1] = t[0];
					wv[2] = 0;
					double lw = sqrt((wv[0] * wv[0]) + (wv[1] * wv[1]));
					if (lw < 1e-9) {
						wv[0] = 1;
						wv[1] = 0;
						lw = 1;
					}
					wv[0] /= lw;
					wv[1] /= lw;
					nv[0] = (t[1] * wv[2]) - (t[2] * wv[1]);
					nv[1] = (t[2] * wv[0]) - (t[0] * wv[2]);
					nv[2] = (t[0] * wv[1]) - (t[1] * wv[0]);
					// 格子 (丸線は n x n、角線は nw x nt) と 1 セルの寸法
					const int gw = (nr > 1) ? nr : nw;
					const int gt = (nr > 1) ? nr : nt;
					int nin = 0;
					if (nr > 1) {
						// 中心 (u, v) (公称間隔 2a/n 単位、半整数または整数) が円内か。
						// u^2 + v^2 と n^2/4 は厳密に表せて等号は起こらない
						for (int iw = 0; iw < nr; iw++) {
							for (int it = 0; it < nr; it++) {
								const double u = (iw + 0.5) - (0.5 * nr);
								const double vv = (it + 0.5) - (0.5 * nr);
								if (((u * u) + (vv * vv)) <= (0.25 * nr * nr)) nin++;
							}
						}
					}
					const double hw = (nr > 1) ? (w->radius * sqrt(PI / nin)) : (w->width / nw);
					const double ht = (nr > 1) ? hw : (w->thick / nt);
					for (int iw = 0; iw < gw; iw++) {
						for (int it = 0; it < gt; it++) {
							double ow, ot;
							if (nr > 1) {
								const double u = (iw + 0.5) - (0.5 * nr);
								const double vv = (it + 0.5) - (0.5 * nr);
								if (((u * u) + (vv * vv)) > (0.25 * nr * nr)) continue;
								ow = u * hw;
								ot = vv * ht;
							}
							else {
								ow = (-0.5 * w->width) + ((iw + 0.5) * hw);
								ot = (-0.5 * w->thick) + ((it + 0.5) * ht);
							}
							seg_t *v = &p->seg[p->nseg];
							*v = full;
							for (int c = 0; c < 3; c++) {
								v->x1[c] = s->x1[c] + (ow * wv[c]) + (ot * nv[c]);
								v->x2[c] = s->x2[c] + (ow * wv[c]) + (ot * nv[c]);
								v->wv[c] = wv[c];
							}
							v->vol = 1;
							v->wid = hw;
							v->width = hw;
							v->thick = ht;
							v->area = hw * ht;
							v->perim = 2 * (hw + ht);
							v->aL = 0.2235 * (hw + ht);
							v->aP = 0.25 * (hw + ht);
							v->res = (w->sigma > 0) ? v->len / (w->sigma * v->area) : 0;
							p->nseg++;
						}
					}
				}
			}
			idprev = id;
		}
	}

	// ── 面導体 (plate) ──────────────────────────────────────────
	for (int i = 0; i < p->nplate; i++) {
		const plate_t *pl = &p->plate[i];
		const int na = pl->ndiva;
		const int nb = pl->ndivb;
		const double la = norm3(pl->ea);
		const double lb = norm3(pl->eb);
		const double ha = la / na;
		const double hb = lb / nb;
		double ta[3], tb[3];
		for (int c = 0; c < 3; c++) {
			ta[c] = pl->ea[c] / la;
			tb[c] = pl->eb[c] / lb;
		}
		// 格子座標 (辺に沿った 0 .. la / 0 .. lb)。
		// grading = 1 なら余弦分布で縁にセルを寄せる (電荷密度の縁特異性
		// ~1/sqrt(d) に合わせる)。0 なら従来どおり等間隔。
		// セルの幅・中心はすべてこの座標配列の隣接中点 (双対格子) から導く
		// ので、非一様でも面を重複なく張り、DC 抵抗の厳密性も保たれる。
		double *xa = (double *)malloc((size_t)(na + 1) * sizeof(double));
		double *xb = (double *)malloc((size_t)(nb + 1) * sizeof(double));
		int *nid = (int *)malloc((size_t)(na + 1) * (nb + 1) * sizeof(int));
		// 地板の面内に寝た板 (容量性 PEEC では P が特異になる) は地板の一部とする
		int flat = p->capacitance && (pl->ndivt <= 1);
		if ((xa == NULL) || (xb == NULL) || (nid == NULL)) {
			printf("%s\n", "*** memory allocation error (plate)");
			free(xa); free(xb); free(nid);
			return 1;
		}
		for (int ia = 0; ia <= na; ia++) {
			xa[ia] = p->grading ? (0.5 * la * (1 - cos(PI * ia / na))) : (ia * ha);
		}
		for (int ib = 0; ib <= nb; ib++) {
			xb[ib] = p->grading ? (0.5 * lb * (1 - cos(PI * ib / nb))) : (ib * hb);
		}

		for (int k = 0, m = 15; flat && (k < 4); k++) {
			double x[3];
			for (int c = 0; c < 3; c++) x[c] = pl->org[c] + ((k & 1) * pl->ea[c]) + ((k >> 1) * pl->eb[c]);
			m &= gp_on(p, x);
			flat = (m != 0);
		}

		// 格子点のノード id (行優先 [ia*(nb+1)+ib])
		for (int ia = 0; ia <= na; ia++) {
			for (int ib = 0; ib <= nb; ib++) {
				double x[3];
				for (int c = 0; c < 3; c++) {
					x[c] = pl->org[c] + (xa[ia] * ta[c]) + (xb[ib] * tb[c]);
				}
				nid[(ia * (nb + 1)) + ib] = flat ? ground_at(p, x, fp_log) : node_at(p, x, &autoid);
			}
		}
		if (flat) {
			fprintf(fp_log, "*** warning : plate #%d lies in the ground plane and is treated as part of it (node 0, no cells)\n", i + 1);
			free(xa);
			free(xb);
			free(nid);
			continue;
		}

		// 電流セルの雛形 (面導体は厚さ thick、幅はセルごとに決まる)
		seg_t proto;
		memset(&proto, 0, sizeof(seg_t));
		proto.shape = SHAPE_PLATE;
		proto.thick = pl->thick;
		proto.sigma = pl->sigma;

		// 厚み方向の分割 (ndivt >= 2 で体積セル化)。
		// 各層は同じ格子ノードを共有する (層間は各格子点で並列接続)。
		// ノードは元の平面に留まるので node = の束縛はそのまま届く。
		// 層のスタックは元の平面を中心に対称に置く : 板の占有体積が
		// ndivt = 1 のリボン (中立面 = 元の平面) と幾何的に一致する。
		const int nt = (pl->ndivt > 1) ? pl->ndivt : 1;
		const double tl = pl->thick / nt;
		double nv[3];                             // 板の法線 = ta x tb
		nv[0] = (ta[1] * tb[2]) - (ta[2] * tb[1]);
		nv[1] = (ta[2] * tb[0]) - (ta[0] * tb[2]);
		nv[2] = (ta[0] * tb[1]) - (ta[1] * tb[0]);

		// 電流セル : 格子線に沿って隣接ノードを結ぶ。幅は双対格子の横幅
		// (格子座標の隣接中点 [lo, hi]。等間隔なら内部 h、端 h/2 に一致)。
		for (int it = 0; it < nt; it++) {
			const double zoff = (it - (0.5 * (nt - 1))) * tl;   // nt = 1 なら 0
		for (int dir = 0; dir < 2; dir++) {
			const int n1 = dir ? nb : na;             // 進行方向の分割数
			const int n2 = dir ? na : nb;             // 横方向の分割数
			const double *x1a = dir ? xb : xa;        // 進行方向の格子座標
			const double *x2a = dir ? xa : xb;        // 横方向の格子座標
			const double *t1 = dir ? tb : ta;
			const double *t2 = dir ? ta : tb;
			for (int j = 0; j <= n2; j++) {
				const double lo = (j == 0) ? x2a[0] : (0.5 * (x2a[j - 1] + x2a[j]));
				const double hi = (j == n2) ? x2a[n2] : (0.5 * (x2a[j] + x2a[j + 1]));
				const double wid = hi - lo;
				const double cen = 0.5 * (lo + hi);   // 帯の中心 (双対区間の中点)
				for (int k = 0; k < n1; k++) {
					seg_t *s = &p->seg[p->nseg];
					proto.wid = wid;
					*s = proto;
					const int ia1 = dir ? j : k;
					const int ib1 = dir ? k : j;
					const int ia2 = dir ? j : (k + 1);
					const int ib2 = dir ? (k + 1) : j;
					s->n1 = nid[(ia1 * (nb + 1)) + ib1];
					s->n2 = nid[(ia2 * (nb + 1)) + ib2];
					for (int c = 0; c < 3; c++) {
						const double base = pl->org[c] + (cen * t2[c]) + (zoff * nv[c]);
						s->x1[c] = base + (x1a[k] * t1[c]);
						s->x2[c] = base + (x1a[k + 1] * t1[c]);
						s->wv[c] = t2[c];
					}
					s->len = x1a[k + 1] - x1a[k];
					s->vol = (nt > 1);
					s->thick = (nt > 1) ? tl : pl->thick;
					s->area = wid * s->thick;
					s->perim = 2 * (wid + s->thick);
					s->width = wid;
					s->aL = 0.2235 * (wid + s->thick);
					s->aP = 0.25 * (wid + s->thick);
					s->res = (pl->sigma > 0) ? s->len / (pl->sigma * s->area) : 0;
					p->nseg++;
				}
			}
		}
		}

		// 電荷セル : 各格子点の双対矩形 (格子座標の隣接中点。端は半分、隅は 1/4)
		for (int ia = 0; ia <= na; ia++) {
			for (int ib = 0; ib <= nb; ib++) {
				const double loa = (ia == 0) ? xa[0] : (0.5 * (xa[ia - 1] + xa[ia]));
				const double hia = (ia == na) ? xa[na] : (0.5 * (xa[ia] + xa[ia + 1]));
				const double lob = (ib == 0) ? xb[0] : (0.5 * (xb[ib - 1] + xb[ib]));
				const double hib = (ib == nb) ? xb[nb] : (0.5 * (xb[ib] + xb[ib + 1]));
				double c0[3], x1[3], x2[3];
				for (int c = 0; c < 3; c++) {
					c0[c] = pl->org[c] + (0.5 * (loa + hia) * ta[c])
					                   + (0.5 * (lob + hib) * tb[c]);
					x1[c] = c0[c] - (0.5 * (hia - loa) * ta[c]);
					x2[c] = c0[c] + (0.5 * (hia - loa) * ta[c]);
				}
				add_chg(p, nid[(ia * (nb + 1)) + ib], x1, x2, hib - lob, tb, &proto);
			}
		}

		free(xa);
		free(xb);
		free(nid);
	}

	// ── パネル (quad / disk) : 構造格子の双対セル ─────────────────
	for (int ip = 0; ip < p->npanel; ip++) {
		p->panel[ip].grading = p->grading;
		const panel_t *pa = &p->panel[ip];
		const int na = pa->ndiva;
		const int nb = pa->ndivb;

		// 地板の面内に寝たパネル (plate と同じ扱い)
		int flat = (p->capacitance && (pa->ndivt <= 1)) ? 15 : 0;
		for (int i = 0; flat && (i <= na); i++) {
			for (int j = 0; flat && (j <= nb); j++) {
				double x[3];
				panel_node(pa, i, j, x);
				flat &= gp_on(p, x);
			}
		}
		if (flat) {
			for (int i = 0; i <= na; i++) {
				for (int j = 0; j <= nb; j++) {
					double x[3];
					panel_node(pa, i, j, x);
					ground_at(p, x, fp_log);
				}
			}
			fprintf(fp_log, "*** warning : panel #%d (quad / disk) lies in the ground plane and is treated as part of it (node 0, no cells)\n", ip + 1);
			continue;
		}

		if (pa->kind == PANEL_QUAD) {
			int *nid = (int *)malloc((size_t)(na + 1) * (nb + 1) * sizeof(int));
			if (nid == NULL) {
				printf("%s\n", "*** memory allocation error (panel)");
				return 1;
			}
			for (int i = 0; i <= na; i++) {
				for (int j = 0; j <= nb; j++) {
					double x[3];
					panel_node(pa, i, j, x);
					nid[(i * (nb + 1)) + j] = node_at(p, x, &autoid);
				}
			}
			// 電流セル : 格子線に沿う枝 (a 方向 / b 方向)
			for (int j = 0; j <= nb; j++) {
				for (int i = 0; i < na; i++) {
					panel_seg(p, pa, nid[(i * (nb + 1)) + j],
						nid[((i + 1) * (nb + 1)) + j], i, j, i + 1, j);
				}
			}
			for (int i = 0; i <= na; i++) {
				for (int j = 0; j < nb; j++) {
					panel_seg(p, pa, nid[(i * (nb + 1)) + j],
						nid[(i * (nb + 1)) + j + 1], i, j, i, j + 1);
				}
			}
			// 電荷セル : 各格子点の双対多角形
			for (int i = 0; i <= na; i++) {
				for (int j = 0; j <= nb; j++) {
					panel_chg(p, pa, nid[(i * (nb + 1)) + j], i, j);
				}
			}
			free(nid);
		}
		else {
			// disk : ノード index は [0] = 中心、[1 + (i-1)*nsec + j]
			int *nid = (int *)malloc((size_t)(1 + (na * nb)) * sizeof(int));
			if (nid == NULL) {
				printf("%s\n", "*** memory allocation error (panel)");
				return 1;
			}
			{
				double x[3];
				panel_node(pa, 0, 0, x);
				nid[0] = node_at(p, x, &autoid);
			}
			for (int i = 1; i <= na; i++) {
				for (int j = 0; j < nb; j++) {
					double x[3];
					panel_node(pa, i, j, x);
					nid[1 + ((i - 1) * nb) + j] = node_at(p, x, &autoid);
				}
			}
			// 電流セル : 半径方向 (中心からのスポークを含む) と周方向
			for (int j = 0; j < nb; j++) {
				for (int i = 0; i < na; i++) {
					const int m1 = (i == 0) ? 0 : (1 + ((i - 1) * nb) + j);
					const int m2 = 1 + (i * nb) + j;
					panel_seg(p, pa, nid[m1], nid[m2], i, j, i + 1, j);
				}
			}
			for (int i = 1; i <= na; i++) {
				for (int j = 0; j < nb; j++) {
					const int m1 = 1 + ((i - 1) * nb) + j;
					const int m2 = 1 + ((i - 1) * nb) + ((j + 1) % nb);
					panel_seg(p, pa, nid[m1], nid[m2], i, j, i, j + 1);
				}
			}
			// 電荷セル : 中心は特別扱い (スポーク中点とセル中心を巡る環)
			{
				seg_t *c = &p->chg[p->nchg];
				memset(c, 0, sizeof(seg_t));
				c->shape = SHAPE_POLY;
				double v0[3], q[3];
				panel_node(pa, 0, 0, v0);
				int n = 0;
				for (int j = 0; j < nb; j++) {
					panel_node(pa, 1, j, q);
					midp(v0, q, &c->pv[3 * n]);
					n++;
					panel_cellcen(pa, 0, j, &c->pv[3 * n]);
					n++;
				}
				c->npv = n;
				memcpy(c->papex, v0, 3 * sizeof(double));
				memcpy(c->x1, v0, 3 * sizeof(double));
				memcpy(c->x2, v0, 3 * sizeof(double));
				const double area = poly_area(c);
				c->len = sqrt(area);
				c->wid = sqrt(area);
				c->thick = pa->thick;
				c->sigma = pa->sigma;
				c->aP = 0.25 * (c->wid + pa->thick);
				p->chgnode[p->nchg] = nid[0];
				p->nchg++;
			}
			for (int i = 1; i <= na; i++) {
				for (int j = 0; j < nb; j++) {
					panel_chg(p, pa, nid[1 + ((i - 1) * nb) + j], i, j);
				}
			}
			free(nid);
		}
	}

	// ── 誘電体ブリック (dielectric) : 過剰容量の体積セル ─────────────
	// ノードは (na+1) x (nb+1) x (nt+1) の 3 次元格子 (導体と接する面は
	// nodetol マージで導体ノードと共有される)。枝は 3 方向で、それぞれ
	// 双対格子の断面をもつ体積セル。節点の双対矩形 (a-b 面内、ノードの
	// t 面上) を束縛電荷セルとして電位係数に参加させる (内部ノードの
	// 束縛電荷は一様場でほぼ 0 なので、面パネル近似は表面電荷が支配的な
	// 配置で正確)。
	const int ncond = p->ngnode;                  // ここまでの節点のうち gcond が立つものが導体の節点
	char *gcond = (char *)malloc((size_t)ncond + 1);
	if (gcond == NULL) return 1;
	if (ncond > 0) memcpy(gcond, p->guse, (size_t)ncond);
	for (int idl = 0; idl < p->ndiel; idl++) {
		const diel_t *dl = &p->diel[idl];
		const int na = dl->ndiva;
		const int nb = dl->ndivb;
		const int nt = dl->ndivt;
		const double la = norm3(dl->ea);
		const double lb = norm3(dl->eb);
		const double ha = la / na;
		const double hb = lb / nb;
		const double ht = dl->thick / nt;
		double ta[3], tb[3], nv[3];
		for (int c = 0; c < 3; c++) {
			ta[c] = dl->ea[c] / la;
			tb[c] = dl->eb[c] / lb;
		}
		nv[0] = (ta[1] * tb[2]) - (ta[2] * tb[1]);
		nv[1] = (ta[2] * tb[0]) - (ta[0] * tb[2]);
		nv[2] = (ta[0] * tb[1]) - (ta[1] * tb[0]);

		// 地板に載った節点 (gon != 0) は電位 0。鏡像と合わせた構造は面について奇対称なので、
		// 面上の節点の束縛電荷と面に沿う分極電流は 0 : そのセルは作らない (作ると、面内の
		// 電荷セルは自分の鏡像と打ち消し合って P が特異になる)。鏡像を陽に置いた格子と厳密に一致する。
		int *nid = (int *)malloc((size_t)(na + 1) * (nb + 1) * (nt + 1) * sizeof(int));
		int *gon = (int *)malloc((size_t)(na + 1) * (nb + 1) * (nt + 1) * sizeof(int));
		if ((nid == NULL) || (gon == NULL)) {
			free(nid);
			free(gcond);
			free(gon);
			printf("%s\n", "*** memory allocation error (dielectric)");
			return 1;
		}
#define DNID(ia, ib, it) nid[((((ia) * (nb + 1)) + (ib)) * (nt + 1)) + (it)]
#define DGON(ia, ib, it) gon[((((ia) * (nb + 1)) + (ib)) * (nt + 1)) + (it)]
		for (int ia = 0; ia <= na; ia++) {
		for (int ib = 0; ib <= nb; ib++) {
			for (int it = 0; it <= nt; it++) {
				double x[3];
				for (int c = 0; c < 3; c++) {
					x[c] = dl->org[c] + (ia * ha * ta[c]) + (ib * hb * tb[c])
					     + (it * ht * nv[c]);
				}
				DGON(ia, ib, it) = gp_on(p, x);
				DNID(ia, ib, it) = DGON(ia, ib, it) ? diel_ground(p, x, fp_log) : node_at(p, x, &autoid);
			}
		}
		}

		// a 方向の枝 (断面 = b, t の双対幅)
		for (int ib = 0; ib <= nb; ib++) {
		for (int it = 0; it <= nt; it++) {
			const double wb = dualw(ib, nb, hb);
			const double ob = dualo(ib, nb, hb);
			const double wt = dualw(it, nt, ht);
			const double ot = dualo(it, nt, ht);
			for (int k = 0; k < na; k++) {
				if (DGON(k, ib, it) & DGON(k + 1, ib, it)) continue;
				double x1[3], x2[3];
				for (int c = 0; c < 3; c++) {
					const double base = dl->org[c] + (((ib * hb) + ob) * tb[c])
					                  + (((it * ht) + ot) * nv[c]);
					x1[c] = base + (k * ha * ta[c]);
					x2[c] = base + ((k + 1) * ha * ta[c]);
				}
				diel_seg(p, x1, x2, DNID(k, ib, it), DNID(k + 1, ib, it),
					tb, wb, wt, dl);
			}
		}
		}
		// b 方向の枝 (断面 = a, t)
		for (int ia = 0; ia <= na; ia++) {
		for (int it = 0; it <= nt; it++) {
			const double wa = dualw(ia, na, ha);
			const double oa = dualo(ia, na, ha);
			const double wt = dualw(it, nt, ht);
			const double ot = dualo(it, nt, ht);
			for (int k = 0; k < nb; k++) {
				if (DGON(ia, k, it) & DGON(ia, k + 1, it)) continue;
				double x1[3], x2[3];
				for (int c = 0; c < 3; c++) {
					const double base = dl->org[c] + (((ia * ha) + oa) * ta[c])
					                  + (((it * ht) + ot) * nv[c]);
					x1[c] = base + (k * hb * tb[c]);
					x2[c] = base + ((k + 1) * hb * tb[c]);
				}
				diel_seg(p, x1, x2, DNID(ia, k, it), DNID(ia, k + 1, it),
					ta, wa, wt, dl);
			}
		}
		}
		// t 方向の枝 (断面 = a, b)
		for (int ia = 0; ia <= na; ia++) {
		for (int ib = 0; ib <= nb; ib++) {
			const double wa = dualw(ia, na, ha);
			const double oa = dualo(ia, na, ha);
			const double wb = dualw(ib, nb, hb);
			const double ob = dualo(ib, nb, hb);
			for (int k = 0; k < nt; k++) {
				if (DGON(ia, ib, k) & DGON(ia, ib, k + 1)) continue;
				double x1[3], x2[3];
				for (int c = 0; c < 3; c++) {
					const double base = dl->org[c] + (((ia * ha) + oa) * ta[c])
					                  + (((ib * hb) + ob) * tb[c]);
					x1[c] = base + (k * ht * nv[c]);
					x2[c] = base + ((k + 1) * ht * nv[c]);
				}
				diel_seg(p, x1, x2, DNID(ia, ib, k), DNID(ia, ib, k + 1),
					ta, wa, wb, dl);
			}
		}
		}

		// 束縛電荷セル : 各ノードの a-b 面内の双対矩形
		seg_t proto;
		memset(&proto, 0, sizeof(seg_t));
		proto.shape = SHAPE_PLATE;
		proto.thick = ht;
		for (int ia = 0; ia <= na; ia++) {
		for (int ib = 0; ib <= nb; ib++) {
			const double wa = dualw(ia, na, ha);
			const double oa = dualo(ia, na, ha);
			const double wb = dualw(ib, nb, hb);
			const double ob = dualo(ib, nb, hb);
			for (int it = 0; it <= nt; it++) {
				if (DGON(ia, ib, it)) continue;
				// 導体の節点の電荷は導体のセルだけに置く。ブリックの大きなセルにもばらまくと、εr -> 1 でも
				// 導体だけの値に戻らない (線が貫くと、分割するほど外れる)
				double x[3];
				for (int c = 0; c < 3; c++) x[c] = dl->org[c] + (ia * ha * ta[c]) + (ib * hb * tb[c]) + (it * ht * nv[c]);
				const int g = find_gnode(p, x);
				if ((g >= 0) && (g < ncond) && gcond[g]) continue;
				double x1[3], x2[3];
				for (int c = 0; c < 3; c++) {
					const double c0 = dl->org[c] + (((ia * ha) + oa) * ta[c])
					                + (((ib * hb) + ob) * tb[c]) + (it * ht * nv[c]);
					x1[c] = c0 - (0.5 * wa * ta[c]);
					x2[c] = c0 + (0.5 * wa * ta[c]);
				}
				add_chg(p, DNID(ia, ib, it), x1, x2, wb, tb, &proto);
			}
		}
		}
#undef DNID
#undef DGON
		free(nid);
		free(gon);
	}
	free(gcond);

	// 両端が同じ節点に併合されたセルは短絡され、R も L も黙って失われる
	// (2 nodetol より長いセルの両端が同じ番号なのは、両端を接地した導体などの正しい入力)
	for (int i = 0; i < p->nseg; i++) {
		const seg_t *s = &p->seg[i];
		if ((s->n1 != s->n2) || (s->len > 2 * p->nodetol)) continue;
		for (int k = 0; k < 2; k++) {
			fprintf(k ? fp_log : stdout, "*** the %.3e m long cell at (%.6g, %.6g, %.6g) is shorted : both ends merge into node %d (nodetol = %g)\n",
				s->len, s->x1[0], s->x1[1], s->x1[2], s->n1, p->nodetol);
		}
		return 1;
	}

	for (int i = 0; i < p->nport; i++) {
		if (p->port[i].n1 != p->port[i].n2) continue;
		printf("*** port #%d is shorted : both terminals are on the ground plane\n", i + 1);
		return 1;
	}

	p->maxid = autoid;
	if (p->nseg == 0) p->compress = 0;            // 導体が全部地板の面内 : 圧縮するセルが無い

	// 地板 (groundplane) : すべてのセルが各地板の + 側 (x_a >= c) にあること。
	// 鏡像法は導体側の空間 (面 1 枚で半空間、2 枚で 1/4、3 枚で 1/8) でのみ
	// 有効なので、はみ出す導体はエラーにする。
	if (p->gp) {
		// 面内に寝た線導体は自分の鏡像と打ち消し合う (P が特異)
		for (int i = 0; p->capacitance && (i < p->nchg); i++) {
			const seg_t *s = &p->chg[i];
			if ((s->npv > 0) || (s->wid > 0) || !(gp_on(p, s->x1) & gp_on(p, s->x2))) continue;
			printf("*** groundplane : a wire / bar runs in the ground plane at (%g, %g, %g) (raise its axis above the plane)\n",
				s->x1[0], s->x1[1], s->x1[2]);
			return 1;
		}
		// side = 1 は平行な 2 枚目の面 (符号を反転して同じ判定に掛ける)
		for (int ks = 0; ks < 2 * p->ngp; ks++) {
			const int k = ks / 2, side = ks % 2;
			if (side && (k != p->gppair)) continue;
			const int a = p->gpax[k];
			const double sd = side ? -1 : 1;
			const double gc = side ? -(p->gpc[k] + p->gpd) : p->gpc[k];
			for (int i = 0; i < p->nseg + p->nchg; i++) {
				const seg_t *s = (i < p->nseg) ? &p->seg[i] : &p->chg[i - p->nseg];
				double mz;
				if (s->npv > 0) {
					mz = sd * s->pv[a];
					for (int q = 1; q < s->npv; q++) {
						if (sd * s->pv[(3 * q) + a] < mz) mz = sd * s->pv[(3 * q) + a];
					}
				}
				else {
					mz = (sd * s->x1[a] < sd * s->x2[a]) ? (sd * s->x1[a]) : (sd * s->x2[a]);
					if (s->wid > 0) {
						// リボンの横方向 (体積セルは厚み方向 nv = t x wv も) の広がり
						double lo = fabs(0.5 * s->wid * s->wv[a]);
						if (s->vol) {
							double t[3], nv[3];
							for (int c = 0; c < 3; c++) {
								t[c] = (s->x2[c] - s->x1[c]) / s->len;
							}
							nv[0] = (t[1] * s->wv[2]) - (t[2] * s->wv[1]);
							nv[1] = (t[2] * s->wv[0]) - (t[0] * s->wv[2]);
							nv[2] = (t[0] * s->wv[1]) - (t[1] * s->wv[0]);
							lo += fabs(0.5 * s->thick * nv[a]);
						}
						mz -= lo;
					}
				}
				if (side && !p->retardation && (i < p->nseg) && (fabs(s->x2[a] - s->x1[a]) > 1e-9 * s->len)) {
					printf("*** groundplane : conductors between two parallel planes must run parallel to them (%c) unless retardation = 1\n", 'x' + a);
					return 1;
				}
				if (side && (mz < gc - p->nodetol)) {
					printf("*** conductor above the second ground plane (%c = %.3e > %.3e)\n", 'x' + a, -mz, -gc);
					return 1;
				}
				if (mz < gc - p->nodetol) {
					printf("*** conductor below ground plane (%c = %.3e < %.3e)\n", 'x' + a, mz, gc);
					fprintf(fp_log, "*** conductor below ground plane (%c = %.3e < %.3e)\n", 'x' + a, mz, gc);
					return 1;
				}
			}
			fprintf(fp_log, "ground plane : %c = %g (image method)\n", 'x' + a, sd * gc);
		}
		for (int k = 0; (p->ngimg > 0) && (k < p->ngo); k++) {
			const double *n = p->gon[k];
			for (int i = 0; i < p->nseg + p->nchg; i++) {
				const seg_t *s = (i < p->nseg) ? &p->seg[i] : &p->chg[i - p->nseg];
				double mz = fmin(dotn(n, s->x1), dotn(n, s->x2));
				if (s->npv > 0) {
					mz = dotn(n, s->pv);
					for (int q = 1; q < s->npv; q++) mz = fmin(mz, dotn(n, &s->pv[3 * q]));
				}
				else if (s->wid > 0) {
					mz -= fabs(0.5 * s->wid * dotn(n, s->wv));
					if (s->vol) {
						double t[3], nv[3];
						for (int c = 0; c < 3; c++) t[c] = (s->x2[c] - s->x1[c]) / s->len;
						nv[0] = (t[1] * s->wv[2]) - (t[2] * s->wv[1]);
						nv[1] = (t[2] * s->wv[0]) - (t[0] * s->wv[2]);
						nv[2] = (t[0] * s->wv[1]) - (t[1] * s->wv[0]);
						mz -= fabs(0.5 * s->thick * dotn(n, nv));
					}
				}
				if (mz < n[3] - p->nodetol) {
					printf("*** conductor below ground plane (normal %g %g %g : %.3e < %.3e)\n", n[0], n[1], n[2], mz, n[3]);
					return 1;
				}
			}
			fprintf(fp_log, "ground plane : normal %g %g %g, distance %g (image method, %d images in total)\n", n[0], n[1], n[2], n[3], p->ngimg);
		}
		if (p->gppair >= 0) fprintf(fp_log, "ground planes : parallel pair, spacing %g m, %d images\n", p->gpd, gp_nimg(p));
		else if (p->ngp > 1) {
			fprintf(fp_log, "ground planes : %d orthogonal planes, %d images\n", p->ngp, (1 << p->ngp) - 1);
		}
	}

	// 近接ノード警告 (マージされなかったが nodetol の 10 倍未満 : 意図しない分離の可能性)
	int nwarn = 0;
	for (int i = 0; (i < p->ngnode) && (nwarn < 10); i++) {
		for (int j = i + 1; (j < p->ngnode) && (nwarn < 10); j++) {
			const double d = dist3(&p->gxyz[3 * i], &p->gxyz[3 * j]);
			if (d < 10 * p->nodetol) {
				fprintf(fp_log, "*** warning : node %d and node %d are separated by only %.3e m\n",
					p->gid[i], p->gid[j], d);
				nwarn++;
			}
		}
	}

	mesh_warn(p, fp_log);

	fprintf(fp_log, "geometry : %d wires + %d plates + %d panels + %d dielectric bricks -> %d cells, %d charge cells, %d nodes\n",
		p->nwire, p->nplate, p->npanel, p->ndiel, p->nseg, p->nchg, p->ngnode);

	// 分散のある誘電体は極の一覧を残す (Debye / Lorentz の書き分けの確認用)
	for (int idl = 0; idl < p->ndiel; idl++) {
		const diel_t *dl = &p->diel[idl];
		if (dl->npole == 0) continue;
		fprintf(fp_log, "dielectric #%d : epsr = %g, eps_inf = %g, %d poles\n",
			idl + 1, dl->epsr, dl->epsinf, dl->npole);
		for (int k = 0; k < dl->npole; k++) {
			if (dl->pkind[k] == POLE_LORENTZ) {
				fprintf(fp_log, "  pole %d : Lorentz f0 = %g Hz, de = %g, g = %g Hz (Q = %g)\n",
					k + 1, dl->pf[k], dl->pde[k], dl->pg[k], dl->pf[k] / dl->pg[k]);
			}
			else if (dl->pkind[k] == POLE_DRUDE) {
				fprintf(fp_log, "  pole %d : Drude   fp = %g Hz, g = %g Hz (sigma_dc = %g S/m)\n",
					k + 1, dl->pf[k], dl->pg[k], 2 * PI * EPS0 * dl->pf[k] * dl->pf[k] / dl->pg[k]);
			}
			else if (dl->pkind[k] == POLE_SIGMA) {
				fprintf(fp_log, "  pole %d : sigma   = %g S/m\n", k + 1, dl->pde[k]);
			}
			else {
				fprintf(fp_log, "  pole %d : Debye   fr = %g Hz, de = %g\n",
					k + 1, dl->pf[k], dl->pde[k]);
			}
		}
	}

	return 0;
}
