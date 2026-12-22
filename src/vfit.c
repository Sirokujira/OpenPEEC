/*
vfit.c

有理関数近似 (vector fitting, vectfit = npoles [S|Y|Z] [iterations])

掃引した多ポートのパラメータ P(s) (S / Y / Z、全要素) を共通の極で
    P_ij(s) ≈ Σ_n r_ij,n / (s − a_n) + d_ij (+ s e_ij : Y / Z のみ)
に当てはめる (Gustavsen–Semlyen の vector fitting、緩和版 relaxed VF と
fast VF の要素ごとの QR 縮約)。極は複素共役の対か実で、不安定な極
(Re a > 0) は虚軸について折り返す。

    1. 極の同定 : 重み関数 σ(s) = Σ c̃_n φ_n(s) + d̃ を全要素で共有し、
       σ P ≈ Σ c_n φ_n + d + s e を線形最小二乗で解く (Re Σ_k σ(s_k) = K の
       正規化行を 1 本足す = 緩和版)。σ の零点が次の極
       = eig(A − b c̃ᵀ / d̃) (A は極の実ブロック対角)。
    2. 留数の同定 : 極を固定し要素ごとに c, d, e を線形最小二乗で解く。

基底は実数の留数を持つ形 : 実の極 a は φ = 1/(s − a)、共役対 a, a* は
    φ_1 = 1/(s − a) + 1/(s − a*),  φ_2 = j/(s − a) − j/(s − a*)
で、留数は a に c_1 + j c_2、a* に c_1 − j c_2。条件数のため s は
ω_max = 2π f_max で規格化して解き、出力のときに戻す。

vfspice = 1 なら Y の有理モデルを R / L / C の SPICE サブサーキットにも書く
(vf_spice)。

外部ライブラリは使わない : 最小二乗は Householder QR、固有値は
Hessenberg 化 (ガウス消去) + Wilkinson シフト付き複素 QR 法。
*/

#include "peec.h"

// 最小二乗 : A [m x n] (行優先、lda = n + 1 で最後の列が右辺) を
// Householder で上三角化する (行 0..n-1 が R と変換後の右辺)
static void house_qr(double *a, int m, int n, int lda)
{
	for (int k = 0; k < n && k < m; k++) {
		double nrm = 0;
		for (int i = k; i < m; i++) nrm += a[(i * lda) + k] * a[(i * lda) + k];
		nrm = sqrt(nrm);
		if (nrm == 0) continue;
		const double alpha = (a[(k * lda) + k] > 0) ? -nrm : nrm;
		// v = x - alpha e1 (a の列 k に上書き)
		a[(k * lda) + k] -= alpha;
		double vv = 0;
		for (int i = k; i < m; i++) vv += a[(i * lda) + k] * a[(i * lda) + k];
		if (vv > 0) {
			for (int j = k + 1; j < lda; j++) {
				double t = 0;
				for (int i = k; i < m; i++) t += a[(i * lda) + k] * a[(i * lda) + j];
				t = 2 * t / vv;
				for (int i = k; i < m; i++) a[(i * lda) + j] -= t * a[(i * lda) + k];
			}
		}
		a[(k * lda) + k] = alpha;
		for (int i = k + 1; i < m; i++) a[(i * lda) + k] = 0;
	}
}

// 列を正規化してから QR で解く。a [m x (n+1)] は破壊される。x [n]
static void ls_solve(double *a, int m, int n, double *x, double *cs)
{
	const int lda = n + 1;
	for (int j = 0; j < n; j++) {
		double s = 0;
		for (int i = 0; i < m; i++) s += a[(i * lda) + j] * a[(i * lda) + j];
		cs[j] = (s > 0) ? (1 / sqrt(s)) : 1;
		for (int i = 0; i < m; i++) a[(i * lda) + j] *= cs[j];
	}
	house_qr(a, m, n, lda);
	// 対角の最大値で相対的に小さい成分は 0 として扱う (階数落ち)
	double dmax = 0;
	for (int k = 0; k < n; k++) {
		if (fabs(a[(k * lda) + k]) > dmax) dmax = fabs(a[(k * lda) + k]);
	}
	for (int k = n - 1; k >= 0; k--) {
		double t = a[(k * lda) + n];
		for (int j = k + 1; j < n; j++) t -= a[(k * lda) + j] * x[j];
		const double d = a[(k * lda) + k];
		x[k] = (fabs(d) > 1e-14 * dmax) ? (t / d) : 0;
	}
	for (int j = 0; j < n; j++) x[j] *= cs[j];
}

// 実行列 h [n x n] の固有値 (ev [n]) : ガウス消去で Hessenberg 化し、
// 複素 QR 法 (Wilkinson シフト、Givens) で求める。収束しなければ 1
static int eig_real(const double *h0, int n, d_complex_t *ev)
{
	double *a = (double *)malloc((size_t)n * n * sizeof(double));
	d_complex_t *h = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t));
	d_complex_t *gc = (d_complex_t *)malloc((size_t)n * sizeof(d_complex_t));
	d_complex_t *gs = (d_complex_t *)malloc((size_t)n * sizeof(d_complex_t));
	memcpy(a, h0, (size_t)n * n * sizeof(double));

	// Hessenberg 化 (相似変換、部分ピボット)
	for (int m = 1; m < n - 1; m++) {
		double x = 0;
		int piv = m;
		for (int j = m; j < n; j++) {
			if (fabs(a[(j * n) + m - 1]) > fabs(x)) {
				x = a[(j * n) + m - 1];
				piv = j;
			}
		}
		if (piv != m) {
			for (int j = m - 1; j < n; j++) {
				const double t = a[(piv * n) + j];
				a[(piv * n) + j] = a[(m * n) + j];
				a[(m * n) + j] = t;
			}
			for (int j = 0; j < n; j++) {
				const double t = a[(j * n) + piv];
				a[(j * n) + piv] = a[(j * n) + m];
				a[(j * n) + m] = t;
			}
		}
		if (x != 0) {
			for (int i = m + 1; i < n; i++) {
				const double y = a[(i * n) + m - 1] / x;
				if (y == 0) continue;
				for (int j = m - 1; j < n; j++) a[(i * n) + j] -= y * a[(m * n) + j];
				for (int j = 0; j < n; j++) a[(j * n) + m] += y * a[(j * n) + i];
			}
		}
	}
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			h[(i * n) + j] = d_complex((j >= i - 1) ? a[(i * n) + j] : 0, 0);
		}
	}

	int hi = n - 1, iter = 0, err = 0;
	while (hi >= 0) {
		if (hi == 0) {
			ev[0] = h[0];
			break;
		}
		// 小さな副対角を探して分離する
		int l = hi;
		while (l > 0) {
			const double s = d_abs(h[((l - 1) * n) + l - 1]) + d_abs(h[(l * n) + l]);
			if (d_abs(h[(l * n) + l - 1]) <= 1e-15 * ((s > 0) ? s : 1)) break;
			l--;
		}
		if (l == hi) {
			ev[hi] = h[(hi * n) + hi];
			hi--;
			iter = 0;
			continue;
		}
		if (++iter > 60 * n) {
			err = 1;
			break;
		}
		// Wilkinson シフト (末尾 2x2 の固有値で h[hi][hi] に近い方)。10 回ごとに例外シフト
		d_complex_t mu;
		const d_complex_t aa = h[((hi - 1) * n) + hi - 1], bb = h[((hi - 1) * n) + hi];
		const d_complex_t cc = h[(hi * n) + hi - 1], dd = h[(hi * n) + hi];
		if ((iter % 10) == 0) {
			mu = d_add(dd, d_complex(0.75 * d_abs(cc), 0.5 * d_abs(cc)));
		}
		else {
			const d_complex_t tr2 = d_rmul(0.5, d_sub(aa, dd));
			const d_complex_t disc = d_add(d_mul(tr2, tr2), d_mul(bb, cc));
			const double r = d_abs(disc), th = atan2(disc.i, disc.r) / 2;
			d_complex_t sq = d_complex(sqrt(r) * cos(th), sqrt(r) * sin(th));
			if ((tr2.r * sq.r + tr2.i * sq.i) < 0) sq = d_rmul(-1, sq);
			const d_complex_t den = d_add(tr2, sq);
			mu = (d_abs(den) > 0) ? d_sub(dd, d_div(d_mul(bb, cc), den)) : dd;
		}
		for (int k = l; k <= hi; k++) h[(k * n) + k] = d_sub(h[(k * n) + k], mu);
		// QR : Givens で副対角を消す (行の回転)
		for (int k = l; k < hi; k++) {
			const d_complex_t x = h[(k * n) + k], y = h[((k + 1) * n) + k];
			const double r = sqrt(d_norm(x) + d_norm(y));
			const d_complex_t c = (r > 0) ? d_rmul(1 / r, x) : d_complex(1, 0);
			const d_complex_t s = (r > 0) ? d_rmul(1 / r, y) : d_complex(0, 0);
			gc[k] = c;
			gs[k] = s;
			for (int j = k; j <= hi; j++) {
				const d_complex_t t1 = h[(k * n) + j], t2 = h[((k + 1) * n) + j];
				h[(k * n) + j] = d_add(d_mul(d_conj(c), t1), d_mul(d_conj(s), t2));
				h[((k + 1) * n) + j] = d_sub(d_mul(c, t2), d_mul(s, t1));
			}
		}
		// RQ : 列の回転 (Gᴴ を右から)
		for (int k = l; k < hi; k++) {
			const d_complex_t c = gc[k], s = gs[k];
			const int imax = (k + 2 <= hi) ? (k + 2) : hi;
			for (int i = l; i <= imax; i++) {
				const d_complex_t t1 = h[(i * n) + k], t2 = h[(i * n) + k + 1];
				h[(i * n) + k] = d_add(d_mul(t1, c), d_mul(t2, s));
				h[(i * n) + k + 1] = d_sub(d_mul(t2, d_conj(c)), d_mul(t1, d_conj(s)));
			}
		}
		for (int k = l; k <= hi; k++) h[(k * n) + k] = d_add(h[(k * n) + k], mu);
	}

	free(a);
	free(h);
	free(gc);
	free(gs);
	return err;
}

// 極の並べ直し : 実の極 (kind 0) を先に、共役対 (kind 1 = 虚部正、kind 2 = その共役) を
// 虚部の昇順に。固有値の共役の対は数値誤差でずれるので順位で組み合わせて平均する。
// 不安定な極は折り返す。
static void sort_poles(d_complex_t *ev, int n, d_complex_t *pole, int *kind)
{
	const double tol = 1e-9;
	double *re = (double *)malloc((size_t)n * sizeof(double));
	d_complex_t *pos = (d_complex_t *)malloc((size_t)n * sizeof(d_complex_t));
	d_complex_t *neg = (d_complex_t *)malloc((size_t)n * sizeof(d_complex_t));
	int nre = 0, npos = 0, nneg = 0;
	for (int k = 0; k < n; k++) {
		const double sc = (d_abs(ev[k]) > 1) ? d_abs(ev[k]) : 1;
		if (fabs(ev[k].i) <= tol * sc) re[nre++] = ev[k].r;
		else if (ev[k].i > 0) pos[npos++] = ev[k];
		else neg[nneg++] = d_conj(ev[k]);
	}
	// 虚部の昇順 (挿入整列)
	for (int a = 1; a < npos; a++) {
		const d_complex_t t = pos[a];
		int b = a - 1;
		while ((b >= 0) && (pos[b].i > t.i)) {
			pos[b + 1] = pos[b];
			b--;
		}
		pos[b + 1] = t;
	}
	for (int a = 1; a < nneg; a++) {
		const d_complex_t t = neg[a];
		int b = a - 1;
		while ((b >= 0) && (neg[b].i > t.i)) {
			neg[b + 1] = neg[b];
			b--;
		}
		neg[b + 1] = t;
	}
	const int npair = (npos < nneg) ? npos : nneg;
	// 組めなかった残りは実の極として扱う (実部だけ使う)
	for (int a = npair; a < npos; a++) re[nre++] = pos[a].r;
	for (int a = npair; a < nneg; a++) re[nre++] = neg[a].r;
	for (int a = 1; a < nre; a++) {
		const double t = re[a];
		int b = a - 1;
		while ((b >= 0) && (re[b] < t)) {
			re[b + 1] = re[b];
			b--;
		}
		re[b + 1] = t;
	}
	int m = 0;
	for (int a = 0; a < nre; a++) {
		pole[m] = d_complex(-fabs(re[a]), 0);
		kind[m++] = 0;
	}
	for (int a = 0; a < npair; a++) {
		const d_complex_t q = d_rmul(0.5, d_add(pos[a], neg[a]));
		pole[m] = d_complex(-fabs(q.r), q.i);
		kind[m++] = 1;
		pole[m] = d_complex(-fabs(q.r), -q.i);
		kind[m++] = 2;
	}
	free(re);
	free(pos);
	free(neg);
}

// 基底 φ_n(s) (n = 0 ... N-1)
static void vf_basis(d_complex_t s, const d_complex_t *pole, const int *kind, int np, d_complex_t *phi)
{
	for (int n = 0; n < np; n++) {
		if (kind[n] == 0) {
			phi[n] = d_inv(d_sub(s, pole[n]));
		}
		else if (kind[n] == 1) {
			const d_complex_t q = d_inv(d_sub(s, pole[n]));
			const d_complex_t qc = d_inv(d_sub(s, d_conj(pole[n])));
			phi[n] = d_add(q, qc);
			const d_complex_t df = d_sub(q, qc);
			phi[n + 1] = d_complex(-df.i, df.r);
			n++;
		}
	}
}

// 留数の同定 (極は固定) : 要素 m ごとに c (N)、d、e (useE のとき) を解く。
// x [M * nl]、誤差の二乗和を返す
static double vf_residues(int nk, int nm, const d_complex_t *hs, const d_complex_t *sk,
	const d_complex_t *pole, const int *kind, int np, int usee, double *x, double *maxerr)
{
	const int nl = np + 1 + usee;
	const int rows = 2 * nk;
	double *a = (double *)malloc((size_t)rows * (nl + 1) * sizeof(double));
	double *cs = (double *)malloc((size_t)(nl + 1) * sizeof(double));
	d_complex_t *phi = (d_complex_t *)malloc((size_t)nk * np * sizeof(d_complex_t));
	for (int k = 0; k < nk; k++) vf_basis(sk[k], pole, kind, np, &phi[(size_t)k * np]);
	double sse = 0;
	*maxerr = 0;
	for (int m = 0; m < nm; m++) {
		for (int k = 0; k < nk; k++) {
			double *r0 = &a[(size_t)(2 * k) * (nl + 1)];
			double *r1 = &a[(size_t)(2 * k + 1) * (nl + 1)];
			for (int n = 0; n < np; n++) {
				r0[n] = phi[((size_t)k * np) + n].r;
				r1[n] = phi[((size_t)k * np) + n].i;
			}
			r0[np] = 1;
			r1[np] = 0;
			if (usee) {
				r0[np + 1] = sk[k].r;
				r1[np + 1] = sk[k].i;
			}
			r0[nl] = hs[((size_t)m * nk) + k].r;
			r1[nl] = hs[((size_t)m * nk) + k].i;
		}
		double *xm = &x[(size_t)m * nl];
		ls_solve(a, rows, nl, xm, cs);
		for (int k = 0; k < nk; k++) {
			d_complex_t v = d_complex(xm[np], 0);
			if (usee) v = d_add(v, d_rmul(xm[np + 1], sk[k]));
			for (int n = 0; n < np; n++) v = d_add(v, d_rmul(xm[n], phi[((size_t)k * np) + n]));
			const double e = d_abs(d_sub(v, hs[((size_t)m * nk) + k]));
			sse += e * e;
			if (!(e <= *maxerr)) *maxerr = e;
		}
	}
	free(a);
	free(cs);
	free(phi);
	return sse;
}

// 極の同定の 1 反復。新しい極を pole / kind に上書きする。失敗で 1
static int vf_poles(int nk, int nm, const d_complex_t *hs, const d_complex_t *sk,
	d_complex_t *pole, int *kind, int np, int usee)
{
	const int nl = np + 1 + usee;
	d_complex_t *phi = (d_complex_t *)malloc((size_t)nk * np * sizeof(d_complex_t));
	for (int k = 0; k < nk; k++) vf_basis(sk[k], pole, kind, np, &phi[(size_t)k * np]);
	double scale = 0;
	for (size_t q = 0; q < (size_t)nm * nk; q++) scale += d_norm(hs[q]);
	scale = sqrt(scale) / nk;
	if (scale == 0) scale = 1;

	double ct[VF_MAXPOLE + 1];
	double dt = 1;
	int err = 0;
	for (int relaxed = 1; relaxed >= 0; relaxed--) {
		const int ns = np + relaxed;          // 共有の未知数 (c̃ と緩和版の d̃)
		const int lda = nl + ns + 1;
		const int rows = 2 * nk;
		const int nred = (nm * ns) + relaxed;
		double *a = (double *)malloc((size_t)rows * lda * sizeof(double));
		double *red = (double *)malloc((size_t)nred * (ns + 1) * sizeof(double));
		double *cs = (double *)malloc((size_t)(lda + 1) * sizeof(double));
		double *x = (double *)malloc((size_t)(ns + 1) * sizeof(double));
		for (int m = 0; m < nm; m++) {
			for (int k = 0; k < nk; k++) {
				const d_complex_t hv = hs[((size_t)m * nk) + k];
				double *r0 = &a[(size_t)(2 * k) * lda];
				double *r1 = &a[(size_t)(2 * k + 1) * lda];
				for (int n = 0; n < np; n++) {
					const d_complex_t f = phi[((size_t)k * np) + n];
					r0[n] = f.r;
					r1[n] = f.i;
					const d_complex_t g = d_mul(hv, f);
					r0[nl + n] = -g.r;
					r1[nl + n] = -g.i;
				}
				r0[np] = 1;
				r1[np] = 0;
				if (usee) {
					r0[np + 1] = sk[k].r;
					r1[np + 1] = sk[k].i;
				}
				if (relaxed) {
					r0[nl + np] = -hv.r;
					r1[nl + np] = -hv.i;
					r0[lda - 1] = 0;
					r1[lda - 1] = 0;
				}
				else {
					r0[lda - 1] = hv.r;
					r1[lda - 1] = hv.i;
				}
			}
			// 要素固有の列だけ正規化 (共有の列の尺度は全要素で揃える)
			for (int j = 0; j < nl; j++) {
				double s = 0;
				for (int i = 0; i < rows; i++) s += a[((size_t)i * lda) + j] * a[((size_t)i * lda) + j];
				const double c = (s > 0) ? (1 / sqrt(s)) : 1;
				for (int i = 0; i < rows; i++) a[((size_t)i * lda) + j] *= c;
			}
			house_qr(a, rows, nl + ns, lda);
			for (int i = 0; i < ns; i++) {
				for (int j = 0; j <= ns; j++) {
					red[((size_t)(m * ns + i) * (ns + 1)) + j] = a[((size_t)(nl + i) * lda) + nl + j];
				}
			}
		}
		if (relaxed) {
			// 正規化 Re Σ_k σ(s_k) = K
			double *r = &red[(size_t)(nm * ns) * (ns + 1)];
			for (int n = 0; n < np; n++) {
				double t = 0;
				for (int k = 0; k < nk; k++) t += phi[((size_t)k * np) + n].r;
				r[n] = scale * t;
			}
			r[np] = scale * nk;
			r[ns] = scale * nk;
		}
		ls_solve(red, nred, ns, x, cs);
		free(a);
		free(red);
		free(cs);
		for (int n = 0; n < np; n++) ct[n] = x[n];
		dt = relaxed ? x[np] : 1;
		free(x);
		// d̃ がほぼ 0 なら緩和版を捨てて d̃ = 1 で解き直す (Gustavsen)
		if (!relaxed || (fabs(dt) > 1e-8)) break;
	}
	free(phi);

	// σ の零点 = eig(A − b c̃ᵀ / d̃)
	double *h = (double *)calloc((size_t)np * np, sizeof(double));
	double *b = (double *)calloc((size_t)np, sizeof(double));
	for (int n = 0; n < np; n++) {
		if (kind[n] == 0) {
			h[(n * np) + n] = pole[n].r;
			b[n] = 1;
		}
		else if (kind[n] == 1) {
			h[(n * np) + n] = pole[n].r;
			h[(n * np) + n + 1] = pole[n].i;
			h[((n + 1) * np) + n] = -pole[n].i;
			h[((n + 1) * np) + n + 1] = pole[n].r;
			b[n] = 2;
			b[n + 1] = 0;
		}
	}
	for (int i = 0; i < np; i++) {
		for (int j = 0; j < np; j++) h[(i * np) + j] -= b[i] * ct[j] / dt;
	}
	d_complex_t *ev = (d_complex_t *)malloc((size_t)np * sizeof(d_complex_t));
	if (eig_real(h, np, ev)) err = 1;
	else sort_poles(ev, np, pole, kind);
	free(h);
	free(b);
	free(ev);
	return err;
}

// 小さな複素行列の逆行列 (ガウス・ジョルダン、部分ピボット)。特異なら 1
static int cinv(d_complex_t *a, int n, d_complex_t *w)
{
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) w[(i * n) + j] = d_complex(i == j, 0);
	}
	for (int k = 0; k < n; k++) {
		int piv = k;
		for (int i = k + 1; i < n; i++) {
			if (d_abs(a[(i * n) + k]) > d_abs(a[(piv * n) + k])) piv = i;
		}
		if (d_abs(a[(piv * n) + k]) == 0) return 1;
		for (int j = 0; j < n; j++) {
			d_complex_t t = a[(k * n) + j];
			a[(k * n) + j] = a[(piv * n) + j];
			a[(piv * n) + j] = t;
			t = w[(k * n) + j];
			w[(k * n) + j] = w[(piv * n) + j];
			w[(piv * n) + j] = t;
		}
		const d_complex_t ip = d_inv(a[(k * n) + k]);
		for (int j = 0; j < n; j++) {
			a[(k * n) + j] = d_mul(a[(k * n) + j], ip);
			w[(k * n) + j] = d_mul(w[(k * n) + j], ip);
		}
		for (int i = 0; i < n; i++) {
			if (i == k) continue;
			const d_complex_t f = a[(i * n) + k];
			for (int j = 0; j < n; j++) {
				a[(i * n) + j] = d_sub(a[(i * n) + j], d_mul(f, a[(k * n) + j]));
				w[(i * n) + j] = d_sub(w[(i * n) + j], d_mul(f, w[(k * n) + j]));
			}
		}
	}
	for (int q = 0; q < n * n; q++) a[q] = w[q];
	return 0;
}

// Y の有理モデルを R / L / C のサブサーキットに書く (vfspice = 1)
// 端子 i と j の間の枝は −Y_ij、端子 i と基準の間の枝は Σ_j Y_ij。枝ごとに
//   d          : 抵抗 1/d、  s e : 容量 e
//   実の極     : r/(s − a) = 1/(sL + R)、L = 1/r、R = −a/r
//   共役対     : (b1 s + b0)/(s² + a1 s + a0) = 1/(sL + R + 1/(sC + G))
// を並列にする。素子の値は負になり得る (受動化はしない)。
// 書いた素子の値から Y を組み直し、近似式・掃引値との差をログに出す。
static int vf_spice(const peec_t *p, const d_complex_t *hs, const d_complex_t *sk,
	const d_complex_t *pole, const int *kind, const double *x, double w0, FILE *fp_log)
{
	const int n = p->nport, nk = p->nfreq, np = p->vfnp, nl = np + 2;
	double ymax = 0, asym = 0;
	for (size_t q = 0; q < (size_t)n * n * nk; q++) {
		if (d_abs(hs[q]) > ymax) ymax = d_abs(hs[q]);
	}
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < i; j++) {
			for (int k = 0; k < nk; k++) {
				const double e = d_abs(d_sub(hs[((size_t)(i * n + j) * nk) + k], hs[((size_t)(j * n + i) * nk) + k]));
				if (e > asym) asym = e;
			}
		}
	}
	if (asym > 1e-6 * ymax) {
		printf("*** vfspice : Y is not reciprocal (max |Y - Y^T| / max |Y| = %.3e)\n", asym / ymax);
		return 1;
	}
	FILE *fp = fopen(FN_VFCIR, "w");
	if (fp == NULL) {
		printf("*** %s open error\n", FN_VFCIR);
		return 1;
	}
	fprintf(fp, "* OpenPEEC rational macromodel (vector fitting of Y, %d poles)\n", np);
	fprintf(fp, "* title : %s\n", p->title);
	fprintf(fp, "* fitted band : %.6e - %.6e Hz (not valid outside; passivity is not enforced)\n",
		freq_at(p, 0), freq_at(p, nk - 1));
	fprintf(fp, "* terminals : P<i> = positive node of port i, REF = common negative node\n");
	fprintf(fp, ".subckt PEECFIT");
	for (int i = 0; i < n; i++) fprintf(fp, " P%d", i + 1);
	fprintf(fp, " REF\n");

	d_complex_t *yn = (d_complex_t *)calloc((size_t)nk * n * n, sizeof(d_complex_t));
	double *c = (double *)malloc((size_t)nl * sizeof(double));
	const double tiny = 1e-12 * ymax;          // 帯域内でこれ以下の項は書かない
	int nel = 0;
	for (int i = 0; i < n; i++) {
		for (int j = i; j < n; j++) {
			// 枝の係数 c (j == i は基準への枝)
			for (int q = 0; q < nl; q++) {
				c[q] = 0;
				if (j == i) {
					for (int m = 0; m < n; m++) {
						c[q] += 0.5 * (x[((size_t)(i * n + m) * nl) + q] + x[((size_t)(m * n + i) * nl) + q]);
					}
				}
				else c[q] = -0.5 * (x[((size_t)(i * n + j) * nl) + q] + x[((size_t)(j * n + i) * nl) + q]);
			}
			char na[32], nb[32], id[32];
			snprintf(na, sizeof(na), "P%d", i + 1);
			if (j == i) {
				snprintf(nb, sizeof(nb), "REF");
				snprintf(id, sizeof(id), "%d_0", i + 1);
			}
			else {
				snprintf(nb, sizeof(nb), "P%d", j + 1);
				snprintf(id, sizeof(id), "%d_%d", i + 1, j + 1);
			}
			// t : 0 ... np-1 = 極、np = d、np + 1 = e
			for (int t = 0; t < nl; t++) {
				if ((t < np) && (kind[t] == 2)) continue;
				// 規格化した分子・分母 (b1 s + b0)/(s² + a1 s + a0)
				double b1 = 0, b0 = 0, a1 = 0, a0 = 0;
				const int pair = (t < np) && (kind[t] == 1);
				if (pair) {
					const d_complex_t a = pole[t];
					b1 = 2 * c[t];
					b0 = -2 * ((c[t] * a.r) + (c[t + 1] * a.i));
					a1 = -2 * a.r;
					a0 = d_norm(a);
				}
				// 帯域内の大きさ
				double mag = 0;
				for (int k = 0; k < nk; k++) {
					const double w = sk[k].i;
					double v;
					if (pair) v = d_abs(d_div(d_complex(b0, b1 * w), d_complex(a0 - (w * w), a1 * w)));
					else if (t < np) v = fabs(c[t]) / d_abs(d_sub(sk[k], pole[t]));
					else v = fabs(c[t]) * ((t == np) ? 1 : w);
					if (v > mag) mag = v;
				}
				if (mag <= tiny) continue;

				double r = 0, l = 0, cp = 0, g = 0;    // 物理単位の素子値
				int par = 0;                           // 1 : 並列 (C, G) の段がある
				if (t == np) {
					r = 1 / c[t];
					fprintf(fp, "RD%s %s %s %.16e\n", id, na, nb, r);
					nel++;
				}
				else if (t == np + 1) {
					cp = c[t] / w0;
					fprintf(fp, "CE%s %s %s %.16e\n", id, na, nb, cp);
					nel++;
				}
				else {
					if (pair) {
						// b1 = 0 は L が無限大になり RLC で書けないので、わずかにずらす
						const double bmin = 1e-5 * fabs(b0) / sqrt(a0);
						if (fabs(b1) < bmin) b1 = (b1 < 0) ? -bmin : bmin;
						const double q0 = b0 / b1, q1 = a1 - q0;
						const double rem = a0 - (q1 * q0);
						l = 1 / (b1 * w0);
						r = q1 / b1;
						par = (fabs(rem) > 1e-14 * (a0 + fabs(q1 * q0)));
						if (par) {
							cp = b1 / (rem * w0);
							g = b0 / rem;
						}
					}
					else {
						l = 1 / (c[t] * w0);
						r = -pole[t].r / c[t];
					}
					// 直列 : L - R - (C || 1/G)。無い段は次の節点を直結する
					char x1[64], x2[64];
					snprintf(x2, sizeof(x2), "%s", nb);
					if (par) snprintf(x2, sizeof(x2), "Y%s_%d", id, t + 1);
					snprintf(x1, sizeof(x1), "%s", x2);
					if (r != 0) snprintf(x1, sizeof(x1), "X%s_%d", id, t + 1);
					fprintf(fp, "L%s_%d %s %s %.16e\n", id, t + 1, na, x1, l);
					nel++;
					if (r != 0) {
						fprintf(fp, "R%s_%d %s %s %.16e\n", id, t + 1, x1, x2, r);
						nel++;
					}
					if (par) {
						fprintf(fp, "C%s_%d %s %s %.16e\n", id, t + 1, x2, nb, cp);
						nel++;
						if (g != 0) {
							fprintf(fp, "RP%s_%d %s %s %.16e\n", id, t + 1, x2, nb, 1 / g);
							nel++;
						}
					}
				}
				// 素子値から枝のアドミタンスを組み直す
				for (int k = 0; k < nk; k++) {
					const double w = sk[k].i * w0;
					d_complex_t y;
					if (t == np) y = d_complex(1 / r, 0);
					else if (t == np + 1) y = d_complex(0, w * cp);
					else {
						d_complex_t z = d_complex(r, w * l);
						if (par) z = d_add(z, d_inv(d_complex(g, w * cp)));
						y = d_inv(z);
					}
					d_complex_t *m = &yn[(size_t)k * n * n];
					m[(i * n) + i] = d_add(m[(i * n) + i], y);
					if (j != i) {
						m[(j * n) + j] = d_add(m[(j * n) + j], y);
						m[(i * n) + j] = d_sub(m[(i * n) + j], y);
						m[(j * n) + i] = d_sub(m[(j * n) + i], y);
					}
				}
			}
		}
	}
	fprintf(fp, ".ends PEECFIT\n");
	fclose(fp);

	// 誤差 : 掃引値 (hs) と近似式 (x) に対して
	double es = 0, ef = 0;
	d_complex_t *phi = (d_complex_t *)malloc((size_t)np * sizeof(d_complex_t));
	for (int k = 0; k < nk; k++) {
		vf_basis(sk[k], pole, kind, np, phi);
		for (int m = 0; m < n * n; m++) {
			const double *xm = &x[(size_t)m * nl];
			d_complex_t v = d_complex(xm[np], xm[np + 1] * sk[k].i);
			for (int q = 0; q < np; q++) v = d_add(v, d_rmul(xm[q], phi[q]));
			const d_complex_t y = yn[((size_t)k * n * n) + m];
			const double e1 = d_abs(d_sub(y, hs[((size_t)m * nk) + k])), e2 = d_abs(d_sub(y, v));
			if (!(e1 <= es)) es = e1;
			if (!(e2 <= ef)) ef = e2;
		}
	}
	free(yn);
	free(c);
	free(phi);
	if (ymax <= 0) ymax = 1;
	fprintf(fp_log, "vfspice : %s, %d elements, max |Y_netlist - Y_sweep| / max |Y| = %.3e, max |Y_netlist - Y_fit| / max |Y| = %.3e\n",
		FN_VFCIR, nel, es / ymax, ef / ymax);
	if (!(es <= 0.01 * ymax)) {
		printf("*** warning : %s differs from the swept Y by %.1f%% of max |Y| (try more poles)\n",
			FN_VFCIR, 100 * es / ymax);
	}
	return 0;
}

int output_vectfit(const peec_t *p, const char *fn, FILE *fp_log)
{
	if (p->vfnp <= 0) return 0;

	const int npt = p->nport;
	const int nm = npt * npt;
	const int nk = p->nfreq;
	const int np = p->vfnp;
	const int usee = (p->vfpar != 'S');
	const double w0 = 2 * PI * freq_at(p, nk - 1);
	const d_complex_t *src = (p->vfpar == 'S') ? p->smat : p->zmat;

	// データ hs[m][k] (m = i*npt + j) と規格化した s_k = j ω_k / ω0
	d_complex_t *hs = (d_complex_t *)malloc((size_t)nm * nk * sizeof(d_complex_t));
	d_complex_t *sk = (d_complex_t *)malloc((size_t)nk * sizeof(d_complex_t));
	d_complex_t *tmp = (d_complex_t *)malloc((size_t)nm * sizeof(d_complex_t));
	d_complex_t *wk = (d_complex_t *)malloc((size_t)nm * sizeof(d_complex_t));
	int err = 0;
	for (int k = 0; k < nk; k++) {
		sk[k] = d_complex(0, 2 * PI * freq_at(p, k) / w0);
		for (int q = 0; q < nm; q++) tmp[q] = src[ZIDX(p, k, 0, 0) + q];
		if ((p->vfpar == 'Y') && cinv(tmp, npt, wk)) {
			printf("*** vectfit : Z is singular at %g Hz (Y does not exist)\n", freq_at(p, k));
			err = 1;
			break;
		}
		for (int q = 0; q < nm; q++) hs[((size_t)q * nk) + k] = tmp[q];
	}
	free(tmp);
	free(wk);
	if (err) {
		free(hs);
		free(sk);
		return 1;
	}

	// 初期極 : 帯域に等間隔の弱減衰の共役対 (a = −β/100 ± jβ)、奇数なら実の極を 1 個
	d_complex_t pole[VF_MAXPOLE];
	int kind[VF_MAXPOLE];
	{
		const double wmin = sk[0].i, wmax = sk[nk - 1].i;
		const int npair = np / 2;
		int m = 0;
		if (np % 2) {
			pole[m] = d_complex(-0.5 * (wmin + wmax), 0);
			kind[m++] = 0;
		}
		for (int a = 0; a < npair; a++) {
			const double beta = (npair > 1) ? (wmin + (wmax - wmin) * a / (npair - 1)) : (0.5 * (wmin + wmax));
			pole[m] = d_complex(-beta / 100, beta);
			kind[m++] = 1;
			pole[m] = d_complex(-beta / 100, -beta);
			kind[m++] = 2;
		}
	}

	const int nl = np + 1 + usee;
	double *x = (double *)malloc((size_t)nm * nl * sizeof(double));
	double h2 = 0;
	for (size_t q = 0; q < (size_t)nm * nk; q++) h2 += d_norm(hs[q]);
	const double hrms = sqrt(h2 / ((double)nm * nk));

	fprintf(fp_log, "\n=== rational approximation (vector fitting) of %c, %d poles, %d iterations ===\n",
		p->vfpar, np, p->vfiter);
	fprintf(fp_log, "  iteration   rms error       relative rms\n");
	double sse = 0, maxe = 0;
	for (int it = 1; it <= p->vfiter; it++) {
		if (vf_poles(nk, nm, hs, sk, pole, kind, np, usee)) {
			printf("%s\n", "*** vectfit : eigenvalue iteration did not converge");
			err = 1;
			break;
		}
		sse = vf_residues(nk, nm, hs, sk, pole, kind, np, usee, x, &maxe);
		const double rms = sqrt(sse / ((double)nm * nk));
		fprintf(fp_log, "  %5d       %.6e    %.6e\n", it, rms, (hrms > 0) ? (rms / hrms) : 0);
	}
	if (err) {
		free(hs);
		free(sk);
		free(x);
		return 1;
	}
	const double rms = sqrt(sse / ((double)nm * nk));

	FILE *fp = fopen(fn, "w");
	if (fp == NULL) {
		printf("*** %s open error\n", fn);
		free(hs);
		free(sk);
		free(x);
		return 1;
	}
	// 物理単位に戻す : a = ω0 a'、r = ω0 r'、e = e'/ω0
	fprintf(fp, "kind,i,j,n,re,im\n");
	fprintf(fp_log, "  pole      Re[1/s]             Im[rad/s]           f = |Im|/2pi [Hz]\n");
	for (int n = 0; n < np; n++) {
		const d_complex_t a = d_rmul(w0, pole[n]);
		fprintf(fp, "pole,0,0,%d,%.15e,%.15e\n", n + 1, a.r, a.i);
		fprintf(fp_log, "  %4d  %+.10e  %+.10e  %.6e\n", n + 1, a.r, a.i, fabs(a.i) / (2 * PI));
	}
	for (int i = 0; i < npt; i++) {
		for (int j = 0; j < npt; j++) {
			const double *xm = &x[(size_t)((i * npt) + j) * nl];
			for (int n = 0; n < np; n++) {
				d_complex_t r;
				if (kind[n] == 0) r = d_complex(xm[n], 0);
				else if (kind[n] == 1) r = d_complex(xm[n], xm[n + 1]);
				else r = d_complex(xm[n - 1], -xm[n]);
				r = d_rmul(w0, r);
				fprintf(fp, "residue,%d,%d,%d,%.15e,%.15e\n", i + 1, j + 1, n + 1, r.r, r.i);
			}
			fprintf(fp, "d,%d,%d,0,%.15e,0\n", i + 1, j + 1, xm[np]);
			fprintf(fp, "e,%d,%d,0,%.15e,0\n", i + 1, j + 1, usee ? (xm[np + 1] / w0) : 0.0);
		}
	}
	fclose(fp);
	fprintf(fp_log, "vectfit : %c, %d poles, rms error = %.6e (relative %.6e), max error = %.6e\n",
		p->vfpar, np, rms, (hrms > 0) ? (rms / hrms) : 0, maxe);
	if (p->vfspice) err = vf_spice(p, hs, sk, pole, kind, x, w0, fp_log);

	free(hs);
	free(sk);
	free(x);
	return err;
}
