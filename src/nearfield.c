/*
nearfield.c

近傍界の後処理 (nearfield = x1 y1 z1 x2 y2 z2 n1 n2 n3)

port #1 を 1 A で励振したときの区間電流 I_m (p->segi) とセル電荷 q_i
(p->cellq)、excitation の行があればポート解を重み w_j で重ね合わせた電流・
電荷 (exc_mix) から、観測点の電界 E と磁界 H を遅延ポテンシャルで求める。
遠方界 (farfield.c) が r -> inf の漸近形だけを見るのに対し、こちらは
1/R, 1/R^2, 1/R^3 の全項を残すので、EMC の近傍界スキャンやプローブ位置での
結合量の見積りに使える。

  A(r)   = (mu0/4pi) sum_m I_m t^_m <g>_m
  phi(r) = (1/4pi eps0) sum_i q_i <g>_i
  E = -j omega A - grad phi,  H = (1/mu0) rot A

exp(+j omega t) 規約なので Green 関数は g(R) = exp(-jkR)/R で、
勾配は grad_r g = -(1 + jkR) exp(-jkR)/R^3 (r - r')。したがって

  E(r) = -j omega mu0/(4pi) sum_m I_m t^_m <g>_m
       +      1/(4pi eps0) sum_i q_i <(1 + jkR) exp(-jkR) (r - r')/R^3>_i
  H(r) =      1/(4pi)      sum_m I_m <(1 + jkR) exp(-jkR) t^_m x (r - r')/R^3>_m

<.>_m はセル上の積分で、電流セルは幅で規格化した線積分 (不変条件 4 と同じ
規約 : リボン / 多角形は (1/wid) x 面積分 が線積分に一致する)、電荷セルは
セル内一様密度の平均 (電位係数 pot_entry と同じ 1/carea 重み) を取る。
求積点はセルの形に依らず polygon.c の cell_qpts() から取る (セル形状と
求積の対応を二重に持たないため)。固定の求積点で足りるのはセルから離れた点だけなので、
セルの寸法の NF_NEAR 倍より近い点では、静的な核 (1/R と (r - r')/R^3) を閉形式で積分し、
遅延の分 (R -> 0 で滑らかな残り) だけを求積点で足す (nf_near)。

k = 0 (retardation = 0) では静的な Coulomb / Biot-Savart にそのまま落ちる。
部分要素も静的なので、場の側だけ遅延を入れない (解と評価を揃える)。
capacitance = 0 では電荷が無いので E は -j omega A の項だけになる。

地板 (groundplane) があるときは鏡像を加える。規約は partial.c / farfield.c と
同一 : 幾何鏡像セル (面の軸 a について x_a -> 2 c - x_a、t^ の a 成分反転) に
電流 -I / 電荷 -q。直交する複数の面では面の部分集合ごとの鏡像に符号
(-1)^(反射回数) を掛ける (gp_sign)。これで各地板上の接線電界が恒等的に 0 に
なる。面の裏は導体内部なので観測点を置いても物理的な意味は無い (ログに注意を出す)。

平面波入射 (planewave) があるときは、同じ観測点で平面波による誘起電流・電荷
(p->segipw / p->cellqpw) の散乱界に入射界 (地板があれば反射波も) を足した
全界を nearpw.csv に出す。入射界は右辺 (mna_rhs_planewave) と同じ pw_waves()
から作るので、到来方向・偏波・反射の規約は 1 箇所に閉じている :

  E_inc(r) = sum_w e0_w ev_w exp(+j k rh_w・r)
  H_inc(r) = sum_w -(1/eta0) rh_w x E_w(r)        (伝搬方向は -rh_w)

入射界は物理的な平面波なので retardation に依らず k = omega/c で評価する
(右辺の起電力も同じ k)。散乱界は上の規約どおり retardation = 0 なら静的。

観測点ごとの評価は互いに独立なので OpenMP 並列にしてもリダクションが無く、
スレッド数によらずビット一致する (不変条件の「並列化」の節)。
*/

#include <limits.h>

#include "peec.h"

// セルごとの求積点列 (CSR 風に詰める : セル k の点は [off[k], off[k+1]))
typedef struct {
	int    *off;
	double *px;
	double *wt;
	double *cs;                   // [4 n] セルの中心と寸法 (端から端まで)
	const seg_t *cell;            // [n]
} nfq_t;

#define NF_NEAR 3                     // 中心までの距離がセルの寸法のこの倍数より近ければ閉形式

static void nfq_free(nfq_t *q)
{
	free(q->off);
	free(q->px);
	free(q->wt);
	free(q->cs);
	q->cs = NULL;
	q->off = NULL;
	q->px = NULL;
	q->wt = NULL;
}

// n 個のセルの求積点を詰める (点数はセル形状で決まるので 2 パス)
static int nfq_build(const seg_t *cell, int n, nfq_t *q)
{
	double *sx = (double *)malloc((size_t)POLY_NQMAX * 3 * sizeof(double));
	double *sw = (double *)malloc((size_t)POLY_NQMAX * sizeof(double));
	q->off = (int *)calloc((size_t)n + 1, sizeof(int));
	q->px = NULL;
	q->wt = NULL;
	q->cs = (double *)malloc(4 * ((size_t)n + 1) * sizeof(double));
	q->cell = cell;
	if ((q->cs == NULL) || (sx == NULL) || (sw == NULL) || (q->off == NULL)) {
		free(sx);
		free(sw);
		return 1;
	}

	for (int k = 0; k < n; k++) {
		const seg_t *s = &cell[k];
		double *c = &q->cs[4 * k], d2 = (s->len * s->len) + (s->wid * s->wid);
		for (int i = 0; i < 3; i++) c[i] = 0.5 * (s->x1[i] + s->x2[i]);
		for (int j = 0; j < s->npv; j++) {
			double r2 = 0;
			for (int i = 0; i < 3; i++) r2 += (s->pv[(3 * j) + i] - c[i]) * (s->pv[(3 * j) + i] - c[i]);
			d2 = fmax(d2, 4 * r2);
		}
		if (s->vol) d2 += s->thick * s->thick;
		c[3] = sqrt(d2);
		q->off[k + 1] = q->off[k] + cell_qpts(&cell[k], 1, 1, sx, sw);
	}
	const int tot = q->off[n];

	q->px = (double *)malloc((size_t)((tot > 0) ? (3 * tot) : 3) * sizeof(double));
	q->wt = (double *)malloc((size_t)((tot > 0) ? tot : 1) * sizeof(double));
	if ((q->px == NULL) || (q->wt == NULL)) {
		free(sx);
		free(sw);
		return 1;
	}

	for (int k = 0; k < n; k++) {
		const int np = cell_qpts(&cell[k], 1, 1, sx, sw);
		memcpy(&q->px[3 * q->off[k]], sx, (size_t)(3 * np) * sizeof(double));
		memcpy(&q->wt[q->off[k]], sw, (size_t)np * sizeof(double));
	}

	free(sx);
	free(sw);
	return 0;
}

/*
線分の静的な積分 (閉形式) : *gs = ∫ w/R ds、gv = ∫ w (x - y)/R³ ds。重みは w = 1 か、傾斜関数の rlen - |y - rnode|

足からの座標 v = s - u で w = α + β v とすると、∫ v^n/R ds と ∫ v^n/R³ ds は初等関数。芯線の中 (軸からの距離 < a) は、
軸の上で発散しないように距離を a で止める (断面に一様な電流の H = I ρ/(2 π a²) になる)
*/
static void nf_line(const seg_t *s, const peec_t *p, int img, const double *pt, const double *rnode, double rlen, double *gs, double *gv)
{
	double x1[3], x2[3], t[3], a[3], d[3], u = 0, r2 = 0, al = 1, be = 0;
	for (int c = 0; c < 3; c++) {
		x1[c] = s->x1[c];
		x2[c] = s->x2[c];
	}
	if (rnode != NULL) {
		// 節点は端点の一方 (鏡像の前の座標で比べる)
		double e1 = 0, e2 = 0;
		for (int c = 0; c < 3; c++) {
			e1 += (x1[c] - rnode[c]) * (x1[c] - rnode[c]);
			e2 += (x2[c] - rnode[c]) * (x2[c] - rnode[c]);
		}
		be = (e1 <= e2) ? -1 : 1;
		al = (e1 <= e2) ? rlen : (rlen - s->len);
	}
	if (img > 0) {
		gp_pt(p, img, x1);
		gp_pt(p, img, x2);
	}
	for (int c = 0; c < 3; c++) {
		t[c] = (x2[c] - x1[c]) / s->len;
		a[c] = pt[c] - x1[c];
		u += a[c] * t[c];
	}
	for (int c = 0; c < 3; c++) {
		d[c] = a[c] - (u * t[c]);
		r2 += d[c] * d[c];
	}
	al += be * u;                 // 足での重み
	const double v1 = -u, v2 = s->len - u, rad = fmax(s->radius, 0.25 * (s->width + s->thick));
	if ((v1 < 0) && (v2 > 0)) r2 = fmax(r2, fmax(rad * rad, 1e-24 * s->len * s->len));
	const double q1 = sqrt((v1 * v1) + r2), q2 = sqrt((v2 * v2) + r2);
	const double i0 = log((q1 + q2 + s->len) / fmax(q1 + q2 - s->len, 1e-15 * s->len));
	const double j0 = (r2 > 0) ? (((v2 / q2) - (v1 / q1)) / r2) : 0;
	const double j1 = (1 / q1) - (1 / q2), j2 = i0 - (v2 / q2) + (v1 / q1);
	*gs = (al * i0) + (be * (q2 - q1));
	for (int c = 0; c < 3; c++) gv[c] = (d[c] * ((al * j0) + (be * j1))) - (t[c] * ((al * j1) + (be * j2)));
}

/*
観測点 pt におけるセル k の積分核

  gs   = sum_q w_q exp(-jkR)/R
  gv[] = sum_q w_q (1 + jkR) exp(-jkR) (r - r')/R^3     (= -grad gs)

img != 0 なら求積点を鏡像 img (面の部分集合、gp_pt) の幾何鏡像に置いて評価する。
*/
static void nf_kernel(const nfq_t *q, int k, const double *pt, double kw,
	const peec_t *p, int img, const double *rnode, double rlen,
	d_complex_t *gs, d_complex_t gv[3])
{
	*gs = d_complex(0, 0);
	for (int c = 0; c < 3; c++) {
		gv[c] = d_complex(0, 0);
	}

	// セルのそば : 静的な核は閉形式、求積は遅延の分 (滑らかな残り) だけ
	double xc[3] = {q->cs[4 * k], q->cs[(4 * k) + 1], q->cs[(4 * k) + 2]};
	if (img > 0) gp_pt(p, img, xc);
	const double dc = ((pt[0] - xc[0]) * (pt[0] - xc[0])) + ((pt[1] - xc[1]) * (pt[1] - xc[1])) + ((pt[2] - xc[2]) * (pt[2] - xc[2]));
	const double lim = NF_NEAR * q->cs[(4 * k) + 3];
	const int near = (dc < lim * lim);
	if (near) {
		const seg_t *s = &q->cell[k];
		double v, h[3], sc = 1;
		if ((s->wid > 0) || (s->npv > 0)) {
			v = cell_field(s, p, img, pt, h);
			sc = s->wid;                      // 求積の重みは面積 (幅で割るのは呼び出し側)
		}
		else nf_line(s, p, img, pt, rnode, rlen, &v, h);
		gs->r = sc * v;
		for (int c = 0; c < 3; c++) gv[c].r = sc * h[c];
		if (kw == 0) return;
	}

	for (int i = q->off[k]; i < q->off[k + 1]; i++) {
		// 鏡像 img (0 = 実セル) の求積点
		double sx[3] = {q->px[3 * i], q->px[(3 * i) + 1], q->px[(3 * i) + 2]};
		if (img > 0) gp_pt(p, img, sx);
		double d[3];
		d[0] = pt[0] - sx[0];
		d[1] = pt[1] - sx[1];
		d[2] = pt[2] - sx[2];
		const double r2 = (d[0] * d[0]) + (d[1] * d[1]) + (d[2] * d[2]);
		if (r2 <= 0) continue;                // 求積点に重なった観測点は落とす
		const double r = sqrt(r2);
		const double kr = kw * r;
		const d_complex_t e = d_complex(cos(kr), -sin(kr));    // exp(-jkR)
		const double st = near ? 1 : 0;                        // 閉形式で足した静的な分を引く
		// basis = 1 の傾斜関数 : 重み (L_h - s)、s = 節点からの距離 (鏡像前の点で測る)
		double w = q->wt[i];
		if (rnode != NULL) {
			const double ax = q->px[3 * i] - rnode[0];
			const double ay = q->px[(3 * i) + 1] - rnode[1];
			const double az = q->px[(3 * i) + 2] - rnode[2];
			w *= rlen - sqrt((ax * ax) + (ay * ay) + (az * az));
		}
		*gs = d_add(*gs, d_rmul(w / r, d_complex(e.r - st, e.i)));
		d_complex_t h = d_mul(d_complex(1, kr), e);
		h = d_rmul(w / (r2 * r), d_complex(h.r - st, h.i));
		for (int c = 0; c < 3; c++) {
			gv[c] = d_add(gv[c], d_rmul(d[c], h));
		}
	}
}

// 平行な 2 枚の地板 + 遅延 : 導波モードの補正 (gpmode.c)。面に平行な電流と電荷は gd、垂直な電流は gn の核を使う
static void nf_modes(const peec_t *p, const nfq_t *qi, const nfq_t *qc,
	const d_complex_t *cur0, const d_complex_t *chg, const double *pt,
	double f, double kw, d_complex_t *ev, d_complex_t *hv)
{
	const double ca = 2 * PI * f * MU0 / (4 * PI), cq = 1 / (4 * PI * EPS0), ch = 1 / (4 * PI);
	const int a = p->gpax[p->gppair];
	d_complex_t gd[4], gn[4];
	for (int m = 0; m < (1 << p->ngp); m++) {
		if ((m >> p->gppair) & 1) continue;
		const double sgn = gp_sign(p, m);
		for (int k = 0; k < p->nseg; k++) {
			const seg_t *s = &p->seg[k];
			double tv[3];
			for (int c = 0; c < 3; c++) tv[c] = (s->x2[c] - s->x1[c]) / s->len;
			gp_vec(p, m, tv);
			for (int i = qi->off[k]; i < qi->off[k + 1]; i++) {
				gp_corr(p, m, kw, pt, &qi->px[3 * i], gd, gn);
				const d_complex_t ic = d_rmul(sgn * qi->wt[i] / ((s->wid > 0) ? s->wid : 1), cur0[k]);
				for (int c = 0; c < 3; c++) {
					const d_complex_t *g = (c == a) ? gn : gd;
					const d_complex_t u = d_rmul(ca * tv[c], d_mul(ic, g[0]));
					ev[c] = d_add(ev[c], d_complex(u.i, -u.r));
					// H = curl A : 成分 c の電流は c1 に -g[c2]、c2 に +g[c1] (t x (-grad G))
					const int c1 = (c + 1) % 3, c2 = (c + 2) % 3;
					hv[c1] = d_sub(hv[c1], d_rmul(ch * tv[c], d_mul(ic, g[1 + c2])));
					hv[c2] = d_add(hv[c2], d_rmul(ch * tv[c], d_mul(ic, g[1 + c1])));
				}
			}
		}
		if ((qc == NULL) || (chg == NULL)) continue;
		for (int n = 0; n < p->ncell; n++) {
			if (p->carea[n] <= 0) continue;
			for (int e = p->csoff[n]; e < p->csoff[n + 1]; e++) {
				const int h = p->csidx[e];
				const double wn = (p->chg[h].wid > 0) ? (1 / p->chg[h].wid) : 1;
				for (int i = qc->off[h]; i < qc->off[h + 1]; i++) {
					gp_corr(p, m, kw, pt, &qc->px[3 * i], gd, gn);
					const d_complex_t qs = d_rmul(sgn * cq * wn * qc->wt[i] / p->carea[n], chg[n]);
					for (int c = 0; c < 3; c++) ev[c] = d_add(ev[c], d_mul(qs, gd[1 + c]));
				}
			}
		}
	}
}

// 観測点 1 点の E / H (散乱界)。cur[nseg] は区間電流、chg[ncell] はセル電荷
// (NULL なら電荷項なし)。port #1 励振と平面波励振で共通。
static void nf_point(const peec_t *p, const nfq_t *qi, const nfq_t *qc,
	const d_complex_t *cur0, const d_complex_t *chg, const double *pt,
	double f, double kw, d_complex_t *ev, d_complex_t *hv)
{
	const double ca = 2 * PI * f * MU0 / (4 * PI);
	const double cq = 1 / (4 * PI * EPS0);
	const double ch = 1 / (4 * PI);
	const int nimg = gp_nimg(p);

	for (int c = 0; c < 3; c++) {
		ev[c] = d_complex(0, 0);
		hv[c] = d_complex(0, 0);
	}

	for (int pass = 0; pass <= nimg; pass++) {
		const int mir = pass;
		const double sgn = (pass > 0) ? gp_sign(p, pass) : 1.0;
		const double kwi = ((pass > 0) && (p->gppair >= 0)) ? 0 : kw;   // 平行な 2 面の鏡像は静的、残りは nf_modes()

		// 電流セル : E の -j omega A 項と H
		for (int k = 0; k < p->nseg; k++) {
			const seg_t *s = &p->seg[k];
			d_complex_t cur = cur0[k];
			double tv[3];
			for (int c = 0; c < 3; c++) {
				tv[c] = (s->x2[c] - s->x1[c]) / s->len;
			}
			if (mir) {
				// 鏡像 : 幾何方向の反射 + 電流 (-1)^|m| 倍 (z 面 1 枚なら水平反転・垂直保存)
				gp_vec(p, mir, tv);
				if (sgn != 1) cur = d_rmul(sgn, cur);      // 平行な 2 面では求積の重みも入る
			}
			// 幅の規格化 (不変条件 4) : 面セルは (1/wid) x 面積分 = 線積分
			const d_complex_t ic = d_rmul((s->wid > 0) ? (1 / s->wid) : 1, cur);
			d_complex_t gs, gv[3];
			nf_kernel(qi, k, pt, kwi, p, mir, NULL, 0, &gs, gv);

			const d_complex_t w = d_mul(ic, gs);
			for (int c = 0; c < 3; c++) {
				const d_complex_t u = d_rmul(ca * tv[c], w);
				ev[c] = d_add(ev[c], d_complex(u.i, -u.r));    // x (-j)
			}
			// t^ x <(1+jkR) e (r - r')/R^3>
			d_complex_t cx[3];
			cx[0] = d_sub(d_rmul(tv[1], gv[2]), d_rmul(tv[2], gv[1]));
			cx[1] = d_sub(d_rmul(tv[2], gv[0]), d_rmul(tv[0], gv[2]));
			cx[2] = d_sub(d_rmul(tv[0], gv[1]), d_rmul(tv[1], gv[0]));
			for (int c = 0; c < 3; c++) {
				hv[c] = d_add(hv[c], d_rmul(ch, d_mul(ic, cx[c])));
			}
		}

		// 電荷セル : E の -grad phi 項 (鏡像電荷は -q)
		if ((qc == NULL) || (chg == NULL)) continue;

		// basis = 1 : 傾斜関数の電流 c_n (L_h - s) ô_h / L_n (c_n = j omega q_n) の
		// -j omega A と H。電荷サブセルの求積点に重み (L_h - s) を掛ける
		if (p->basis) {
			for (int i = 0; i < p->ncell; i++) {
				if (p->carea[i] <= 0) continue;
				const d_complex_t cn = d_rmul(1 / p->carea[i], d_mul(d_complex(0, 2 * PI * f), chg[i]));
				for (int e = p->csoff[i]; e < p->csoff[i + 1]; e++) {
					const int h = p->csidx[e];
					const seg_t *s = &p->chg[h];
					const double *nd = s->nend ? s->x2 : s->x1;
					const double *fa = s->nend ? s->x1 : s->x2;
					double ov[3];
					for (int c = 0; c < 3; c++) {
						ov[c] = (fa[c] - nd[c]) / s->len;
					}
					d_complex_t ic = cn;
					if (mir) {
						gp_vec(p, mir, ov);
						if (sgn != 1) ic = d_rmul(sgn, ic);
					}
					d_complex_t gs, gv[3];
					nf_kernel(qc, h, pt, kwi, p, mir, nd, s->len, &gs, gv);
					const d_complex_t w = d_mul(ic, gs);
					for (int c = 0; c < 3; c++) {
						const d_complex_t u = d_rmul(ca * ov[c], w);
						ev[c] = d_add(ev[c], d_complex(u.i, -u.r));
					}
					d_complex_t cx[3];
					cx[0] = d_sub(d_rmul(ov[1], gv[2]), d_rmul(ov[2], gv[1]));
					cx[1] = d_sub(d_rmul(ov[2], gv[0]), d_rmul(ov[0], gv[2]));
					cx[2] = d_sub(d_rmul(ov[0], gv[1]), d_rmul(ov[1], gv[0]));
					for (int c = 0; c < 3; c++) {
						hv[c] = d_add(hv[c], d_rmul(ch, d_mul(ic, cx[c])));
					}
				}
			}
		}
		for (int i = 0; i < p->ncell; i++) {
			if (p->carea[i] <= 0) continue;
			const d_complex_t qcell = chg[i];
			const double scl = sgn * cq / p->carea[i];
			for (int e = p->csoff[i]; e < p->csoff[i + 1]; e++) {
				const int h = p->csidx[e];
				const seg_t *s = &p->chg[h];
				// サブセル電荷 = q_cell x len_h / carea (セル内一様密度)
				const double wn = (s->wid > 0) ? (1 / s->wid) : 1;
				d_complex_t gs, gv[3];
				nf_kernel(qc, h, pt, kwi, p, mir, NULL, 0, &gs, gv);
				const d_complex_t qs = d_rmul(scl * wn, qcell);
				for (int c = 0; c < 3; c++) {
					ev[c] = d_add(ev[c], d_mul(qs, gv[c]));
				}
			}
		}
	}
	if ((p->gppair >= 0) && (kw > 0)) nf_modes(p, qi, qc, cur0, chg, pt, f, kw, ev, hv);
}

// 曲面の誘電体の束縛電荷 x (導体に接する分 [nchg] と表面パネル) が作る静電界を ev に加える
static void nf_bound(const peec_t *p, const nfq_t *qc, const nfq_t *qp, const seg_t *pan, int npan,
	const d_complex_t *x, const double *pt, d_complex_t *ev)
{
	for (int m = 0; m <= gp_nimg(p); m++) {
		const double sgn = (m > 0) ? gp_sign(p, m) : 1;
		for (int i = 0; i < p->nchg + npan; i++) {
			const int h = i - p->nchg;
			const seg_t *s = (h < 0) ? &p->chg[i] : &pan[h];
			if ((x[i].r == 0) && (x[i].i == 0)) continue;
			d_complex_t gs, gv[3];
			nf_kernel((h < 0) ? qc : qp, (h < 0) ? i : h, pt, 0, p, m, NULL, 0, &gs, gv);
			const d_complex_t q = d_rmul(sgn / (4 * PI * EPS0 * s->len * ((s->wid > 0) ? s->wid : 1)), x[i]);
			for (int c = 0; c < 3; c++) ev[c] = d_add(ev[c], d_mul(q, gv[c]));
		}
	}
}

// 平面波の入射界 (地板があれば反射波も) を ev / hv に加える
static void nf_incident(const pw_wave_t *w, int nw, double kinc, const double *pt,
	d_complex_t *ev, d_complex_t *hv)
{
	const double eta0 = MU0 * C0;
	for (int iw = 0; iw < nw; iw++) {
		const double *rh = w[iw].rh;
		const double ph = kinc * ((rh[0] * pt[0]) + (rh[1] * pt[1]) + (rh[2] * pt[2]));
		const d_complex_t a = d_mul(w[iw].e0, d_complex(cos(ph), sin(ph)));
		d_complex_t e[3];
		for (int c = 0; c < 3; c++) {
			e[c] = d_rmul(w[iw].ev[c], a);
			ev[c] = d_add(ev[c], e[c]);
		}
		// H = -(1/eta0) rh x E
		d_complex_t h[3];
		h[0] = d_sub(d_rmul(rh[1], e[2]), d_rmul(rh[2], e[1]));
		h[1] = d_sub(d_rmul(rh[2], e[0]), d_rmul(rh[0], e[2]));
		h[2] = d_sub(d_rmul(rh[0], e[1]), d_rmul(rh[1], e[0]));
		for (int c = 0; c < 3; c++) {
			hv[c] = d_sub(hv[c], d_rmul(1 / eta0, h[c]));
		}
	}
}

static void nf_header(FILE *fp)
{
	fprintf(fp, "frequency[Hz],x[m],y[m],z[m],"
		"Ex_real[V/m],Ex_imag[V/m],Ey_real[V/m],Ey_imag[V/m],Ez_real[V/m],Ez_imag[V/m],"
		"Hx_real[A/m],Hx_imag[A/m],Hy_real[A/m],Hy_imag[A/m],Hz_real[A/m],Hz_imag[A/m],"
		"absE[V/m],absH[A/m]\n");
}

static void nf_write(FILE *fp, double f, const double *pts, const d_complex_t *ev,
	const d_complex_t *hv, int np)
{
	for (int i = 0; i < np; i++) {
		double ae = 0, ah = 0;
		for (int c = 0; c < 3; c++) {
			ae += d_norm(ev[(3 * i) + c]);
			ah += d_norm(hv[(3 * i) + c]);
		}
		fprintf(fp, "%.9e,%.9e,%.9e,%.9e",
			f, pts[3 * i], pts[(3 * i) + 1], pts[(3 * i) + 2]);
		for (int c = 0; c < 3; c++) {
			fprintf(fp, ",%.9e,%.9e", ev[(3 * i) + c].r, ev[(3 * i) + c].i);
		}
		for (int c = 0; c < 3; c++) {
			fprintf(fp, ",%.9e,%.9e", hv[(3 * i) + c].r, hv[(3 * i) + c].i);
		}
		fprintf(fp, ",%.9e,%.9e\n", sqrt(ae), sqrt(ah));
	}
}

// nearfield の格子を平坦化した観測点 [3 n]。below = 地板の裏側の点があるか。NULL = 失敗
static double *nf_points(const peec_t *p, int *n, int *isbelow)
{
	// 観測点を平坦化する (周波数に依らないので一度だけ作る)
	size_t npt = 0;
	for (int ig = 0; ig < p->nnf; ig++) {
		npt += (size_t)(p->nf[ig].n[0] + 1) * (size_t)(p->nf[ig].n[1] + 1)
		     * (size_t)(p->nf[ig].n[2] + 1);
	}
	if (npt > (size_t)INT_MAX) {
		printf("%s\n", "*** nearfield : too many observation points");
		return NULL;
	}

	double *pts = (double *)malloc(npt * 3 * sizeof(double));
	if (pts == NULL) {
		printf("%s\n", "*** memory allocation error (nearfield)");
		return NULL;
	}
	size_t ip = 0;
	int below = 0;
	for (int ig = 0; ig < p->nnf; ig++) {
		const nf_t *g = &p->nf[ig];
		for (int i0 = 0; i0 <= g->n[0]; i0++) {
		for (int i1 = 0; i1 <= g->n[1]; i1++) {
		for (int i2 = 0; i2 <= g->n[2]; i2++) {
			const int idx[3] = {i0, i1, i2};
			for (int c = 0; c < 3; c++) {
				pts[(3 * ip) + c] = (g->n[c] > 0)
					? (g->p1[c] + ((g->p2[c] - g->p1[c]) * idx[c] / g->n[c]))
					: g->p1[c];
			}
			for (int k = 0; k < p->ngp; k++) {
				if (pts[(3 * ip) + p->gpax[k]] < p->gpc[k]) below = 1;
			}
			for (int k = 0; (p->ngimg > 0) && (k < p->ngo); k++) {
				const double *n = p->gon[k], *x = &pts[3 * ip];
				if ((n[0] * x[0]) + (n[1] * x[1]) + (n[2] * x[2]) < n[3] - p->nodetol) below = 1;
			}
			ip++;
		}
		}
		}
	}
	*n = (int)npt;
	*isbelow = below;
	return pts;
}

/*
直流の B (dcfield = 1、bdc.csv) : nearfield の点で、枝の直流 cur [nseg] と磁化の状態 x の界。動作点が決まった所から呼ぶ
*/
int output_bdc(const peec_t *p, const double *cur, const d_complex_t *x, FILE *fp_log)
{
	int np = 0, below = 0, i;
	double *pts = nf_points(p, &np, &below);
	if (pts == NULL) return 1;
	d_complex_t *bv = (d_complex_t *)malloc((size_t)3 * np * sizeof(d_complex_t));
	d_complex_t *c = (d_complex_t *)malloc(((size_t)p->nseg + 1) * sizeof(d_complex_t));
	FILE *fp = ((bv != NULL) && (c != NULL)) ? fopen(FN_BDC, "w") : NULL;
	if (fp == NULL) {
		if ((bv == NULL) || (c == NULL)) printf("%s\n", "*** memory allocation error (dcfield)");
		else printf("*** file %s open error.\n", FN_BDC);
		free(pts);
		free(bv);
		free(c);
		return 1;
	}
	for (int j = 0; j < p->nseg; j++) c[j] = d_complex(cur[j], 0);
#ifdef _OPENMP
#pragma omp parallel for
#endif
	for (i = 0; i < np; i++) {
		if (p->vsf != NULL) satv_b(p, c, x, &pts[3 * i], &bv[3 * i]);
		else msurf_b(p, c, x, &pts[3 * i], &bv[3 * i]);
	}
	fprintf(fp, "x[m],y[m],z[m],Bx[T],By[T],Bz[T],absB[T]\n");
	for (i = 0; i < np; i++) {
		const double b[3] = {MU0 * bv[3 * i].r, MU0 * bv[(3 * i) + 1].r, MU0 * bv[(3 * i) + 2].r};
		fprintf(fp, "%.9e,%.9e,%.9e,%.9e,%.9e,%.9e,%.9e\n", pts[3 * i], pts[(3 * i) + 1], pts[(3 * i) + 2], b[0], b[1], b[2],
			sqrt((b[0] * b[0]) + (b[1] * b[1]) + (b[2] * b[2])));
	}
	fclose(fp);
	fprintf(fp_log, "dcfield : %d point(s)\n", np);
	if (below) fprintf(fp_log, "*** warning : dcfield point behind a ground plane is inside the conductor\n");
	free(pts);
	free(bv);
	free(c);
	return 0;
}

int output_near(const peec_t *p, const char *fn, const char *fnpw, FILE *fp_log)
{
	if (p->nnf <= 0) return 0;
	if ((p->segi == NULL) || (p->nseg <= 0) || (p->nport <= 0)) return 0;

	// 観測点は周波数に依らないので一度だけ作る
	int nall = 0, below = 0;
	double *pts = nf_points(p, &nall, &below);
	if (pts == NULL) return 1;
	const size_t npt = (size_t)nall;
	d_complex_t *ev = (d_complex_t *)malloc(npt * 3 * sizeof(d_complex_t));
	d_complex_t *hv = (d_complex_t *)malloc(npt * 3 * sizeof(d_complex_t));
	// excitation の重ね合わせ用 (電流 nseg、電荷 ncell)
	d_complex_t *cbuf = (d_complex_t *)malloc((size_t)p->nseg * sizeof(d_complex_t));
	d_complex_t *qbuf = (d_complex_t *)malloc((size_t)((p->ncell > 0) ? p->ncell : 1) * sizeof(d_complex_t));
	if ((ev == NULL) || (hv == NULL) || (cbuf == NULL) || (qbuf == NULL)) {
		printf("%s\n", "*** memory allocation error (nearfield)");
		free(pts); free(ev); free(hv); free(cbuf); free(qbuf);
		return 1;
	}

	// セルの求積点 (幾何なので周波数に依らない)
	nfq_t qi = {NULL, NULL, NULL, NULL, NULL};
	nfq_t qc = {NULL, NULL, NULL, NULL, NULL};
	const int hascharge = (p->cellq != NULL) && (p->nchg > 0) && (p->ncell > 0);
	if (nfq_build(p->seg, p->nseg, &qi) ||
	    (hascharge && nfq_build(p->chg, p->nchg, &qc))) {
		printf("%s\n", "*** memory allocation error (nearfield)");
		nfq_free(&qi); nfq_free(&qc);
		free(pts); free(ev); free(hv); free(cbuf); free(qbuf);
		return 1;
	}
	if (!hascharge) {
		fprintf(fp_log, "*** warning : nearfield without capacitance = 1 (no charge; E keeps only the -j omega A term)\n");
	}
	if (below) {
		fprintf(fp_log, "*** warning : nearfield point behind a ground plane is inside the conductor\n");
	}

	// 平面波 (planewave) の全界 : 誘起電流があるときだけ
	const int dopw = p->pw && (p->segipw != NULL) && (fnpw != NULL);

	FILE *fp = fopen(fn, "w");
	FILE *fpw = dopw ? fopen(fnpw, "w") : NULL;
	if ((fp == NULL) || (dopw && (fpw == NULL))) {
		printf("*** file %s open error.\n", (fp == NULL) ? fn : fnpw);
		if (fp != NULL) fclose(fp);
		if (fpw != NULL) fclose(fpw);
		nfq_free(&qi); nfq_free(&qc);
		free(pts); free(ev); free(hv); free(cbuf); free(qbuf);
		return 1;
	}
	nf_header(fp);
	if (fpw != NULL) nf_header(fpw);

	// 曲面の誘電体 : 表面パネルの求積点と束縛電荷
	nfq_t qp = {NULL, NULL, NULL, NULL, NULL};
	const seg_t *pan = NULL;
	int npan = 0, ret = 0;
	d_complex_t *xb = NULL;
	if (p->ndbody > 0) {
		pan = dsurf_panels(p, &npan);
		xb = (d_complex_t *)malloc((size_t)(p->nchg + npan) * sizeof(d_complex_t));
		if ((xb == NULL) || nfq_build(pan, npan, &qp)) ret = 1;
		fprintf(fp_log, "nearfield : H holds the conductor currents only (polarization currents of dball / drod are left out)\n");
	}

	// 磁性体の磁化の状態 (励振の重みで重ね合わせる)
	const int nms = (p->msx != NULL) ? msurf_nstate(p) : 0;
	d_complex_t *mbuf = (d_complex_t *)malloc((size_t)(nms + 1) * sizeof(d_complex_t));
	if (mbuf == NULL) ret = 1;

	const int np = (int)npt;
	for (int ifreq = 0; (ret == 0) && (ifreq < p->nfreq); ifreq++) {
		const double f = freq_at(p, ifreq);
		// retardation = 0 の解は静的な部分要素から出ているので場も静的に評価する
		const double kw = p->retardation ? (2 * PI * f / C0) : 0;
		const d_complex_t *cur = exc_mix(p, &p->segi[DIDX(p, ifreq, 0, 0)], p->nseg, cbuf);
		const d_complex_t *chg = hascharge
			? exc_mix(p, &p->cellq[QIDX(p, ifreq, 0, 0)], p->ncell, qbuf) : NULL;
		const d_complex_t *msx = (nms > 0) ? exc_mix(p, &p->msx[(size_t)ifreq * p->nport * nms], nms, mbuf) : NULL;
		if ((xb != NULL) && dsurf_bound(p, f, chg, NULL, 0, 0, xb)) {
			ret = 1;
			break;
		}
		int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (i = 0; i < np; i++) {
			nf_point(p, &qi, hascharge ? &qc : NULL, cur, chg, &pts[3 * i], f, kw,
				&ev[3 * i], &hv[3 * i]);
			if (msx != NULL) msurf_nf_add(p, msx, 2 * PI * f, &pts[3 * i], &ev[3 * i], &hv[3 * i]);
			if (xb != NULL) nf_bound(p, &qc, &qp, pan, npan, xb, &pts[3 * i], &ev[3 * i]);
		}
		nf_write(fp, f, pts, ev, hv, np);

		if (fpw != NULL) {
			// 散乱界 (誘起電流・電荷) + 入射界 (実際の波数 k = omega/c)
			const double kinc = 2 * PI * f / C0;
			pw_wave_t w[PW_WMAX];
			const int nw = pw_waves(p, kinc, w);
			const d_complex_t *curpw = &p->segipw[(size_t)ifreq * p->nseg];
			const d_complex_t *chgpw = (hascharge && (p->cellqpw != NULL))
				? &p->cellqpw[(size_t)ifreq * p->ncell] : NULL;
			if ((xb != NULL) && dsurf_bound(p, f, chgpw, w, nw, kinc, xb)) {
				ret = 1;
				break;
			}
#ifdef _OPENMP
#pragma omp parallel for
#endif
			for (i = 0; i < np; i++) {
				nf_point(p, &qi, (chgpw != NULL) ? &qc : NULL, curpw, chgpw, &pts[3 * i],
					f, kw, &ev[3 * i], &hv[3 * i]);
				if (xb != NULL) nf_bound(p, &qc, &qp, pan, npan, xb, &pts[3 * i], &ev[3 * i]);
				if (msx != NULL) msurf_nf_add(p, &p->msxpw[(size_t)ifreq * nms], 2 * PI * f, &pts[3 * i], &ev[3 * i], &hv[3 * i]);
				nf_incident(w, nw, kinc, &pts[3 * i], &ev[3 * i], &hv[3 * i]);
			}
			nf_write(fpw, f, pts, ev, hv, np);
		}
	}

	fprintf(fp_log, "nearfield : %d grid(s), %d point(s) x %d frequency%s\n",
		p->nnf, np, p->nfreq, dopw ? " (+ plane-wave total field)" : "");
	fflush(fp_log);

	if (ret) printf("%s\n", "*** memory allocation error (nearfield)");
	nfq_free(&qp);
	free(xb);
	free(mbuf);
	nfq_free(&qi);
	nfq_free(&qc);
	free(pts);
	free(ev);
	free(hv);
	free(cbuf);
	free(qbuf);
	fclose(fp);
	if (fpw != NULL) fclose(fpw);

	return ret;
}

/*
磁性体の中の磁束密度と磁気損失 (corefield = n → core.csv)

物体を体積要素に分け、要素の代表点で B を求める (線の界 + 磁化の等価な表面電流の界。
B = μ0 μr H としないのは、開いた芯の H が 1/μr 程度の小さい差で、誤差が μr 倍になるため : msurf_b)。
  球 : 半径 n × θ n × φ 2n、 円柱・環 : 半径 n × 軸 n × 周 4n、 多角形の押し出し : 端面の三角形を n² 個ずつ × 厚さ n
要素の体積は厳密 (球と円柱は平面のパネルではなく元の曲面のもの)。磁気損失は P = (ω μ0 μ'' / 2) Σ |B / (μ0 μr)|² dV で、
励振は波高値 1 A なので、端子抵抗の磁性体による増分 ΔR = 2P と独立に一致する
*/
#define CF_MAXPT 200000               // 点の総数の上限

static void cf_add(double *q, size_t *n, const double *x, double dv)
{
	if (q != NULL) {
		for (int c = 0; c < 3; c++) q[(4 * *n) + c] = x[c];
		q[(4 * *n) + 3] = dv;
	}
	(*n)++;
}

// 物体 b の要素の中心と体積を q [4 x 点数] に入れる (q = NULL なら数えるだけ)。0 = 正常
static int cf_points(const dbody_t *b, int m, double *q, size_t *n)
{
	double x[3];
	if (b->kind == DBODY_BALL) {
		const double dr = b->r / m, dt = PI / m, dp = PI / m;
		for (int i = 0; i < m; i++) {
			const double r0 = i * dr, r1 = (i + 1) * dr, r = 0.5 * (r0 + r1), vr = ((r1 * r1 * r1) - (r0 * r0 * r0)) / 3;
			for (int j = 0; j < m; j++) {
				const double th = (j + 0.5) * dt, vt = cos(j * dt) - cos((j + 1) * dt);
				for (int k = 0; k < 2 * m; k++) {
					const double ph = (k + 0.5) * dp;
					x[0] = b->c1[0] + (r * sin(th) * cos(ph));
					x[1] = b->c1[1] + (r * sin(th) * sin(ph));
					x[2] = b->c1[2] + (r * cos(th));
					cf_add(q, n, x, vr * vt * dp);
				}
			}
		}
	}
	else if (b->kind == DBODY_ROD) {
		double a[3], u[3], v[3], len = 0;
		for (int c = 0; c < 3; c++) {
			a[c] = b->c2[c] - b->c1[c];
			len += a[c] * a[c];
		}
		len = sqrt(len);
		for (int c = 0; c < 3; c++) a[c] /= len;
		const int k0 = (fabs(a[0]) <= fabs(a[1])) ? ((fabs(a[0]) <= fabs(a[2])) ? 0 : 2) : ((fabs(a[1]) <= fabs(a[2])) ? 1 : 2);
		const double s = sqrt(1 - (a[k0] * a[k0]));
		for (int c = 0; c < 3; c++) u[c] = (((c == k0) ? 1 : 0) - (a[k0] * a[c])) / s;
		for (int c = 0; c < 3; c++) v[c] = (a[(c + 1) % 3] * u[(c + 2) % 3]) - (a[(c + 2) % 3] * u[(c + 1) % 3]);
		const double dr = (b->r - b->ri) / m, dz = len / m, dp = PI / (2 * m);
		for (int i = 0; i < m; i++) {
			const double r = b->ri + ((i + 0.5) * dr);
			for (int j = 0; j < m; j++) {
				for (int k = 0; k < 4 * m; k++) {
					const double ph = (k + 0.5) * dp;
					for (int c = 0; c < 3; c++) x[c] = b->c1[c] + ((j + 0.5) * dz * a[c]) + (r * ((cos(ph) * u[c]) + (sin(ph) * v[c])));
					cf_add(q, n, x, r * dr * dp * dz);
				}
			}
		}
	}
	else {
		pmesh_t g;
		if (prism_mesh(b, &g)) return 1;
		for (int t = 0; t < g.nt; t++) {
			const double *p0 = &g.x[2 * g.v[3 * t]], *p1 = &g.x[2 * g.v[(3 * t) + 1]], *p2 = &g.x[2 * g.v[(3 * t) + 2]];
			const double e1[2] = {(p1[0] - p0[0]) / m, (p1[1] - p0[1]) / m}, e2[2] = {(p2[0] - p0[0]) / m, (p2[1] - p0[1]) / m};
			const double dv = 0.5 * fabs((e1[0] * e2[1]) - (e1[1] * e2[0])) * b->thick / m;
			for (int i = 0; i < m; i++) {
				for (int j = 0; j < m - i; j++) {
					for (int s = 0; s < ((i + j < m - 1) ? 2 : 1); s++) {
						const double fa = i + ((s + 1) / 3.0), fb = j + ((s + 1) / 3.0);
						const double pu = p0[0] + (fa * e1[0]) + (fb * e2[0]), pv = p0[1] + (fa * e1[1]) + (fb * e2[1]);
						for (int k = 0; k < m; k++) {
							for (int c = 0; c < 3; c++) x[c] = b->c1[c] + (pu * b->ax[0][c]) + (pv * b->ax[1][c]) + ((k + 0.5) * b->thick / m * b->ax[2][c]);
							cf_add(q, n, x, dv);
						}
					}
				}
			}
		}
		prism_mesh_free(&g);
	}
	return 0;
}

// 点 i (座標 x) の B/μ0。場所ごとの飽和では要素の状態から取り出す
static void core_b(const peec_t *p, const d_complex_t *cur, const d_complex_t *msx, int i, const double *x, d_complex_t *h)
{
	if (p->vsf == NULL) msurf_b(p, cur, msx, x, h);
	else memcpy(h, &msx[SATV_NST * i], 3 * sizeof(d_complex_t));
}

int output_core(const peec_t *p, const char *fn, FILE *fp_log)
{
	if ((p->ncf <= 0) || (p->segi == NULL) || (p->msx == NULL)) return 0;

	size_t npt = 0;
	int ret = 0;
	int *first = (int *)malloc((size_t)(p->nmbody + 1) * sizeof(int));
	if (first == NULL) {
		printf("%s\n", "*** memory allocation error (corefield)");
		return 1;
	}
	for (int b = 0; (ret == 0) && (b < p->nmbody); b++) {
		first[b] = (int)npt;
		if (p->vsf != NULL) {
			// 場所ごとの飽和 : その要素をそのまま使う (corefield の分割数は使わない)
			double w[4];
			while ((npt < (size_t)satv_ncell(p)) && (satv_cell(p, (int)npt, w) == b)) npt++;
			continue;
		}
		ret = cf_points(&p->mbody[b], p->ncf, NULL, &npt);
		if (npt > CF_MAXPT) {
			printf("*** corefield : too many points (more than %d); use a smaller number of divisions\n", CF_MAXPT);
			free(first);
			return 1;
		}
	}
	first[p->nmbody] = (int)npt;

	const int nms = msurf_nstate(p), np = (int)npt, nw = p->ncw;
	double *q = (double *)malloc((4 * npt + 1) * sizeof(double));
	d_complex_t *hv = (d_complex_t *)malloc((3 * npt + 1) * sizeof(d_complex_t));
	d_complex_t *cbuf = (d_complex_t *)malloc((size_t)p->nseg * sizeof(d_complex_t));
	d_complex_t *mbuf = (d_complex_t *)malloc((size_t)(nms + 1) * sizeof(d_complex_t));
	// corewave : 波形のあるポートごとの 1 A の H と、折れ点の時刻・電流・B
	const size_t nwt = (size_t)nw * CW_MAX;
	d_complex_t *hw = (d_complex_t *)malloc(((3 * npt * (size_t)nw) + 1) * sizeof(d_complex_t));
	double *tw = (double *)malloc((((size_t)nw + 6) * nwt + 1) * sizeof(double));     // t [nwt] + b [3 nwt] + work [2 nwt + 1] + 電流 [nwt * nw]
	FILE *fp = NULL;
	if (ret || (q == NULL) || (hv == NULL) || (cbuf == NULL) || (mbuf == NULL) || (hw == NULL) || (tw == NULL)) {
		printf("%s\n", "*** memory allocation error (corefield)");
		ret = 1;
		goto done;
	}
	for (int k = 0; (p->vsf != NULL) && (k < np); k++) satv_cell(p, k, &q[4 * k]);
	if (p->vsf == NULL) npt = 0;
	for (int b = 0; (p->vsf == NULL) && (ret == 0) && (b < p->nmbody); b++) ret = cf_points(&p->mbody[b], p->ncf, q, &npt);
	if (ret) {
		printf("%s\n", "*** memory allocation error (corefield)");
		goto done;
	}
	fp = fopen(fn, "w");
	if (fp == NULL) {
		printf("*** file %s open error.\n", fn);
		ret = 1;
		goto done;
	}
	fprintf(fp, "frequency[Hz],body,x[m],y[m],z[m],dV[m^3],Bx_real[T],Bx_imag[T],By_real[T],By_imag[T],Bz_real[T],Bz_imag[T],absB[T],loss[W/m^3]%s%s%s\n", (p->nstm > 0) ? ",peakB[T],steinmetz[W/m^3]" : "", (nw > 0) ? ",Bpp[T],igse[W/m^3]" : "", (p->ndcl > 0) ? ",absHdc[A/m],dcfactor" : "");
	fprintf(fp_log, "=== flux density and loss in the magnetic bodies (%s) ===\n", (p->nexc > 0) ? "excitation" : "1 A into port #1");
	fprintf(fp_log, "%14s %5s %8s %13s %13s %13s %13s%s%s\n", "frequency[Hz]", "body", "points", "volume[m^3]", "max|B|[T]", "rms|B|[T]", "loss[W]", (p->nstm > 0) ? "  steinmetz[W]" : "", (nw > 0) ? "       iGSE[W]" : "");

	double *bw = &tw[nwt], *work = &tw[4 * nwt], *iw = &tw[(6 * nwt) + 1];
	const int nt = (nw > 0) ? igse_times(p, tw, iw) : 0;

	for (int ifreq = 0; ifreq < p->nfreq; ifreq++) {
		const double f = freq_at(p, ifreq), omega = 2 * PI * f;
		const d_complex_t *cur = exc_mix(p, &p->segi[DIDX(p, ifreq, 0, 0)], p->nseg, cbuf);
		const d_complex_t *msx = exc_mix(p, &p->msx[(size_t)ifreq * p->nport * nms], nms, mbuf);
		int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
		for (i = 0; i < np; i++) core_b(p, cur, msx, i, &q[4 * i], &hv[3 * i]);
		for (int j = 0; j < nw; j++) {
			const d_complex_t *cj = &p->segi[DIDX(p, ifreq, p->cw[j].port, 0)];
			const d_complex_t *mj = &p->msx[(((size_t)ifreq * p->nport) + p->cw[j].port) * nms];
			d_complex_t *hj = &hw[3 * npt * (size_t)j];
#ifdef _OPENMP
#pragma omp parallel for
#endif
			for (i = 0; i < np; i++) core_b(p, cj, mj, i, &q[4 * i], &hj[3 * i]);
		}
		for (int b = 0; b < p->nmbody; b++) {
			const d_complex_t mu = msurf_mu(&p->mbody[b], f);
			const double wl = -0.5 * omega * mu.i / (d_norm(mu) * MU0);     // 損失の密度 = wl |B|²
			double vol = 0, bmax = 0, b2 = 0, loss = 0, ls = 0, lg = 0;
			const stm_t *st = NULL;     // 物体を指定した行を優先し、無ければ全体の行
			for (int k = 0; k < p->nstm; k++) {
				if ((p->stm[k].body == b + 1) || ((p->stm[k].body == 0) && (st == NULL))) st = &p->stm[k];
			}
			// 直流重畳による損失の倍率
			const dcl_t *dl = NULL;
			double hx = 0;
			for (int k = 0; k < p->ndcl; k++) {
				if ((p->dcl[k].body == b + 1) || ((p->dcl[k].body == 0) && (dl == NULL))) dl = &p->dcl[k];
			}
			const double ki = ((nw > 0) && (st != NULL)) ? igse_ki(st) : 0;
			for (int k = first[b]; k < first[b + 1]; k++) {
				const double *x = &q[4 * k];
				const double hd = (p->vsf != NULL) ? satv_hdc(p, k) : p->mbody[b].hdc;
				const double fd = (dl != NULL) ? dcl_factor(dl, hd) : 1;
				hx = fmax(hx, hd);
				double s = 0;
				d_complex_t bb = d_complex(0, 0);     // B・B (共役なし)
				fprintf(fp, "%.9e,%d,%.9e,%.9e,%.9e,%.9e", f, b + 1, x[0], x[1], x[2], x[3]);
				for (int c = 0; c < 3; c++) {
					const d_complex_t v = d_rmul(MU0, hv[(3 * k) + c]);
					s += d_norm(v);
					bb = d_add(bb, d_mul(v, v));
					fprintf(fp, ",%.9e,%.9e", v.r, v.i);
				}
				const double pd = (p->vsf != NULL) ? satv_loss(p, k, f, msx) : (wl * s);
				fprintf(fp, ",%.9e,%.9e", sqrt(s), pd);
				if (p->nstm > 0) {
					// 1 周期の |B(t)| の最大値 = 偏波の楕円の長半径 (直線なら sqrt(s)、円なら sqrt(s / 2))
					const double pk = sqrt(0.5 * (s + d_abs(bb)));
					const double ps = (st != NULL) ? fd * st->k * pow(f, st->alpha) * pow(pk, st->beta) : 0;
					fprintf(fp, ",%.9e,%.9e", pk, ps);
					ls += ps * x[3];
				}
				if (nw > 0) {
					// 各巻線の 1 A の B は同相とみなし、大きさに実部の符号を付けた実数で重ねる
					for (int m = 0; m < 3 * nt; m++) bw[m] = 0;
					for (int j = 0; j < nw; j++) {
						for (int c = 0; c < 3; c++) {
							const d_complex_t v = hw[(3 * ((npt * (size_t)j) + (size_t)k)) + (size_t)c];
							const double b1 = MU0 * ((v.r < 0) ? -d_abs(v) : d_abs(v));
							for (int m = 0; m < nt; m++) bw[(3 * m) + c] += b1 * iw[(m * nw) + j];
						}
					}
					double bpp;
					const double pg = fd * igse_loss(st, ki, f, nt, tw, bw, work, &bpp);
					fprintf(fp, ",%.9e,%.9e", bpp, pg);
					lg += pg * x[3];
				}
				if (p->ndcl > 0) fprintf(fp, ",%.9e,%.9e", hd, fd);
				fprintf(fp, "\n");
				vol += x[3];
				b2 += s * x[3];
				loss += pd * x[3];
				bmax = fmax(bmax, sqrt(s));
			}
			fprintf(fp_log, "%14.5e %5d %8d %13.5e %13.5e %13.5e %13.5e", f, b + 1, first[b + 1] - first[b], vol, bmax, sqrt(b2 / vol), loss);
			if (st != NULL) fprintf(fp_log, " %13.5e", ls);
			else if (p->nstm > 0) fprintf(fp_log, " %13s", "-");
			if (nw > 0) {
				if (st != NULL) fprintf(fp_log, " %13.5e", lg);
				else fprintf(fp_log, " %13s", "-");
			}
			fprintf(fp_log, "\n");
			if ((ifreq == 0) && (dl != NULL) && (hx > dl->h[dl->n] * (1 + 1e-9))) {
				char str[256];
				snprintf(str, sizeof(str), "*** warning : body %d : the DC field (%.4g A/m) is beyond the last point of dcloss (%.4g A/m); the last factor is used", b + 1, hx, dl->h[dl->n]);
				printf("%s\n", str);
				fprintf(fp_log, "%s\n", str);
			}
		}
	}
	fflush(fp_log);
done:
	if (fp != NULL) fclose(fp);
	free(first);
	free(q);
	free(hv);
	free(cbuf);
	free(mbuf);
	free(hw);
	free(tw);
	return ret;
}
