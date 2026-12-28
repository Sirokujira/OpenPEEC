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

// 折り返した極の |Re| (規格化)。ちょうど 0 だと s が極に一致したとき 1/(s − a) が発散する
// (Z の直列コンデンサの極は s = 0) ので、丸め誤差より十分小さい下限を付ける
static double stable_re(double r)
{
	return (fabs(r) > 1e-30) ? fabs(r) : 1e-30;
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
		pole[m] = d_complex(-stable_re(re[a]), 0);
		kind[m++] = 0;
	}
	for (int a = 0; a < npair; a++) {
		const d_complex_t q = d_rmul(0.5, d_add(pos[a], neg[a]));
		pole[m] = d_complex(-stable_re(q.r), q.i);
		kind[m++] = 1;
		pole[m] = d_complex(-stable_re(q.r), -q.i);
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
// wt [nm * nk] は行の重み (NULL = 一様)。誤差は重みを掛けない値で返す
static double vf_residues(int nk, int nm, const d_complex_t *hs, const d_complex_t *sk, const double *wt,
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
			for (int j = 0; (wt != NULL) && (j <= nl); j++) {
				r0[j] *= wt[((size_t)m * nk) + k];
				r1[j] *= wt[((size_t)m * nk) + k];
			}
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
static int vf_poles(int nk, int nm, const d_complex_t *hs, const d_complex_t *sk, const double *wt,
	d_complex_t *pole, int *kind, int np, int usee)
{
	const int nl = np + 1 + usee;
	d_complex_t *phi = (d_complex_t *)malloc((size_t)nk * np * sizeof(d_complex_t));
	for (int k = 0; k < nk; k++) vf_basis(sk[k], pole, kind, np, &phi[(size_t)k * np]);
	double scale = 0;
	for (size_t q = 0; q < (size_t)nm * nk; q++) scale += d_norm(hs[q]) * ((wt != NULL) ? (wt[q] * wt[q]) : 1);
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
				for (int j = 0; (wt != NULL) && (j < lda); j++) {
					r0[j] *= wt[((size_t)m * nk) + k];
					r1[j] *= wt[((size_t)m * nk) + k];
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

// 掃引した行列 (S / Y / Z = par) の最大値を返し、非相反なら 1 (key = NULL ならメッセージ無し)
static int vf_recip(const d_complex_t *hs, int n, int nk, char par, const char *key, double *ymax)
{
	double asym = 0;
	*ymax = 0;
	for (size_t q = 0; q < (size_t)n * n * nk; q++) {
		if (d_abs(hs[q]) > *ymax) *ymax = d_abs(hs[q]);
	}
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < i; j++) {
			for (int k = 0; k < nk; k++) {
				const double e = d_abs(d_sub(hs[((size_t)(i * n + j) * nk) + k], hs[((size_t)(j * n + i) * nk) + k]));
				if (e > asym) asym = e;
			}
		}
	}
	if (asym > 1e-6 * (*ymax)) {
		if (key == NULL) return 1;
		printf("*** %s : %c is not reciprocal (max |%c - %c^T| / max |%c| = %.3e)\n", key, par, par, par, par, asym / (*ymax));
		return 1;
	}
	return 0;
}

// 実対称行列 a [n x n] を巡回 Jacobi 法で対角化し、最小固有値を返す。
// a の対角に固有値が残る。v != NULL なら列に固有ベクトル
static double sym_eig(double *a, int n, double *v)
{
	if (v != NULL) {
		for (int q = 0; q < n * n; q++) v[q] = ((q % (n + 1)) == 0) ? 1 : 0;
	}
	for (int sweep = 0; sweep < 60; sweep++) {
		double off = 0, dia = 0;
		for (int i = 0; i < n; i++) {
			dia += a[(i * n) + i] * a[(i * n) + i];
			for (int j = 0; j < i; j++) off += a[(i * n) + j] * a[(i * n) + j];
		}
		if (off <= 1e-32 * dia) break;
		for (int i = 0; i < n - 1; i++) {
			for (int j = i + 1; j < n; j++) {
				const double g = a[(i * n) + j];
				if (g == 0) continue;
				const double th = (a[(j * n) + j] - a[(i * n) + i]) / (2 * g);
				const double t = ((th >= 0) ? 1 : -1) / (fabs(th) + sqrt((th * th) + 1));
				const double c = 1 / sqrt((t * t) + 1), sn = t * c;
				for (int k = 0; k < n; k++) {
					const double x = a[(k * n) + i], y = a[(k * n) + j];
					a[(k * n) + i] = (c * x) - (sn * y);
					a[(k * n) + j] = (sn * x) + (c * y);
				}
				for (int k = 0; k < n; k++) {
					const double x = a[(i * n) + k], y = a[(j * n) + k];
					a[(i * n) + k] = (c * x) - (sn * y);
					a[(j * n) + k] = (sn * x) + (c * y);
				}
				for (int k = 0; (v != NULL) && (k < n); k++) {
					const double x = v[(k * n) + i], y = v[(k * n) + j];
					v[(k * n) + i] = (c * x) - (sn * y);
					v[(k * n) + j] = (sn * x) + (c * y);
				}
			}
		}
	}
	double m = a[0];
	for (int i = 1; i < n; i++) {
		if (a[(i * n) + i] < m) m = a[(i * n) + i];
	}
	return m;
}

// モデルの S(jw) の 1 − σ_max (w の規約は vf_gmin と同じ)。sg != NULL なら特異値を大きい順に
// sg [n] へ、特異ベクトルから作った制約の重み P_ij = −conj(u_i) v_j を pm [n x n x n] へ入れる
// (Re Σ P_ij S_ij = −σ)。S^H S (エルミート) は 2n x 2n の実対称行列にして解く
static double vf_sigma(double w, int n, int np, const d_complex_t *pole, const int *kind,
	const double *x, d_complex_t *phi, double *sg, d_complex_t *pm)
{
	const int nl = np + 1, m = 2 * n;
	double buf[2 * 64];
	d_complex_t sbuf[16];
	double *a = (n <= 4) ? buf : (double *)malloc((size_t)2 * m * m * sizeof(double));
	d_complex_t *sm = (n <= 4) ? sbuf : (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t));
	double *v = &a[m * m];
	if (w >= 0) vf_basis(d_complex(0, w), pole, kind, np, phi);
	for (int q = 0; q < n * n; q++) {
		const double *u = &x[(size_t)q * nl];
		double re = u[np], im = 0;
		for (int k = 0; (w >= 0) && (k < np); k++) {
			re += u[k] * phi[k].r;
			im += u[k] * phi[k].i;
		}
		sm[q] = d_complex(re, im);
	}
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			d_complex_t t = d_complex(0, 0);
			for (int k = 0; k < n; k++) t = d_add(t, d_mul(d_conj(sm[(k * n) + i]), sm[(k * n) + j]));
			a[(i * m) + j] = a[((i + n) * m) + j + n] = t.r;
			a[((i + n) * m) + j] = t.i;
			a[(i * m) + j + n] = -t.i;
		}
	}
	sym_eig(a, m, (sg != NULL) ? v : NULL);
	double smax = 0;
	for (int i = 0; i < m; i++) {
		if (a[(i * m) + i] > smax) smax = a[(i * m) + i];
	}
	if (sg != NULL) {
		// 固有値は 2 重に出る (v と jv)。大きい順に取り、採用済みと複素直交な成分だけを残す
		d_complex_t *vs = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t));
		int ns = 0;
		for (int it = 0; (it < m) && (ns < n); it++) {
			int b = -1;
			for (int i = 0; i < m; i++) {
				if ((b < 0) || (a[(i * m) + i] > a[(b * m) + b])) b = i;
			}
			const double s2 = a[(b * m) + b];
			a[(b * m) + b] = -1e300;     // 採用済み
			d_complex_t *vc = &vs[ns * n];
			for (int i = 0; i < n; i++) vc[i] = d_complex(v[(i * m) + b], v[((i + n) * m) + b]);
			for (int c = 0; c < ns; c++) {
				d_complex_t t = d_complex(0, 0);
				for (int i = 0; i < n; i++) t = d_add(t, d_mul(d_conj(vs[(c * n) + i]), vc[i]));
				for (int i = 0; i < n; i++) vc[i] = d_sub(vc[i], d_mul(t, vs[(c * n) + i]));
			}
			double nr = 0;
			for (int i = 0; i < n; i++) nr += d_norm(vc[i]);
			if (nr < 0.1) continue;
			for (int i = 0; i < n; i++) vc[i] = d_rmul(1 / sqrt(nr), vc[i]);
			const double s1 = sqrt((s2 > 0) ? s2 : 0);
			sg[ns] = s1;
			for (int i = 0; i < n; i++) {
				d_complex_t u = d_complex(0, 0);
				for (int k = 0; k < n; k++) u = d_add(u, d_mul(sm[(i * n) + k], vc[k]));
				u = d_rmul((s1 > 0) ? (-1 / s1) : 0, u);
				for (int j = 0; j < n; j++) pm[(((ns * n) + i) * n) + j] = d_mul(d_conj(u), vc[j]);
			}
			ns++;
		}
		for (; ns < n; ns++) sg[ns] = 0;
		free(vs);
	}
	if (n > 4) {
		free(a);
		free(sm);
	}
	return 1 - sqrt(smax);
}

// 受動性の余裕 : モデルの Re Y(jw) の対称部の最小固有値 (w は規格化、w < 0 なら w → ∞ の
// 極限 = d)。sp = 1 (S のモデル) なら 1 − σ_max
static double vf_gmin(int sp, double w, int n, int np, const d_complex_t *pole, const int *kind,
	const double *x, d_complex_t *phi, double *g, double *v)
{
	const int nl = np + 2;
	if (sp) return vf_sigma(w, n, np, pole, kind, x, phi, NULL, NULL);
	if (w >= 0) vf_basis(d_complex(0, w), pole, kind, np, phi);
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			const double *u = &x[(size_t)((i * n) + j) * nl], *ut = &x[(size_t)((j * n) + i) * nl];
			double t = u[np] + ut[np];
			if (w >= 0) {
				for (int q = 0; q < np; q++) t += (u[q] + ut[q]) * phi[q].r;
			}
			g[(i * n) + j] = 0.5 * t;
		}
	}
	return sym_eig(g, n, v);
}

static int cmp_double(const void *a, const void *b)
{
	const double u = *(const double *)a, v = *(const double *)b;
	return (u > v) - (u < v);
}

/*
Y の有理モデルの受動性 (vfpassive = 1 : 検査、2 : 受動化)

安定なモデル Y(s) = C (sI − A)⁻¹ B + D + s E が受動 ⇔ 全ての w で
G(w) = Re Y(jw) が半正定値、かつ E が半正定値。掃引点だけを見ると点の間や帯域外の
違反を見逃すので、λmin(G(w)) が水準 −lev を横切る w を固有値問題で全部求める :

  det(Y(jw) + Y(jw)ᴴ + 2 lev I) = 0 となる w は、R = D + Dᵀ + 2 lev I として
    M = [ A − B R⁻¹ C     −B R⁻¹ Bᵀ      ]
        [ Cᵀ R⁻¹ C        −Aᵀ + Cᵀ R⁻¹ Bᵀ ]
  の虚軸上の固有値 jw (Boyd–Balakrishnan)。横切る点の間の中点で λmin を調べれば
  その区間の違反の有無が決まる。虚軸の判定の許容を緩めても調べる区間が増えるだけ
  なので、判定の誤差に強い。ただし弱減衰の極 (幅 |Re a| が周波数の 1e-6 など) の鋭い
  違反は、横切る点の対が固有値の丸め誤差に埋もれて落ちる (実際に踏んだ) ので、
  全部の極の周辺 (|Re a| の倍数だけ離れた点) を必ず区間の端に加える。

受動化は極を固定し、帯域内の変化 Σ_k |ΔY(jw_k)|² を最小にする留数・定数項・e の修正
Δx を、線形の制約 vᵀ G(w) v >= 0 (違反の見つかった w と固有ベクトル v) のもとで求め、
違反が無くなるまで制約を足す (切除平面法。G は x に線形なので凸で、足した制約は
常に受動性の必要条件)。制約 a の双対変数を λ_a とすると
    Δx_ij = Σ_a λ_a v_ai v_aj W⁻¹ φ_a,   K_ab = (v_a·v_b)² φ_aᵀ W⁻¹ φ_b
(W : 帯域内の基底の Gram 行列) で、λ >= 0 の二次計画は有効制約法 (Lawson–Hanson) で解く (条件が悪く、座標ごとの
反復では収束しない)。
帯域外の極の寄与は W で軽いので、帯域内をほとんど変えずに直せる。残った違反は
全ポートと基準の間の一様なコンダクタンスで消す。

Z のモデルも条件は同じ (Re Z と E が半正定値) で、一様な項は各ポートに直列の抵抗になる。

S のモデル (sp = 1) では受動 ⇔ 全ての w で σ_max(S(jw)) <= 1 (S に s E の項は無い)。
余裕を 1 − σ_max に置き換えて同じ手順を使う。σ が γ = 1 + lev を横切る w は、
R = γ² I − DᵀD として
    M = [ A + B R⁻¹ Dᵀ C          B R⁻¹ Bᵀ          ]
        [ −Cᵀ (I + D R⁻¹ Dᵀ) C    −Aᵀ − Cᵀ D R⁻¹ Bᵀ ]
の虚軸上の固有値。制約は Re(uᴴ S(jw) v) <= 1 (u, v は違反の見つかった特異ベクトル)。
単位ベクトルの u, v なら左辺は常に σ_max 以下なので、これも受動性の必要条件で、S に線形。
残った違反はモデル全体の一様な縮小で消す。
Y の制約も同じ形 (重み P_ij = v_i v_j) で書けるので、制約 a の重みを P_a、
f_a,ij = Re(P_a,ij φ(jw_a)) として Δx_ij = Σ_a λ_a W⁻¹ f_a,ij、K_ab = Σ_ij f_a,ijᵀ W⁻¹ f_b,ij。
*/

// λmin(G) < −lev となる区間を探し、各区間の最小点を wv に入れて個数を返す
// (w → ∞ の極限は −1)。失敗で −1。gmin / wmin は見た中での最小値
#define VF_MAXVIOL 256
static int vf_violation(int sp, int n, int np, const d_complex_t *pole, const int *kind, const double *x,
	double lev, double *wv, double *gmin, double *wmin)
{
	const int nl = np + (sp ? 1 : 2), ns = n * np, nh = 2 * ns;
	d_complex_t *phi = (d_complex_t *)malloc((size_t)np * sizeof(d_complex_t));
	double *g = (double *)malloc((size_t)n * n * sizeof(double));
	d_complex_t *rc = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t));
	d_complex_t *wk = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t));
	double *h = (double *)malloc((size_t)nh * nh * sizeof(double));
	double *cm = (double *)malloc((size_t)n * ns * sizeof(double));      // C
	double *rcm = (double *)calloc((size_t)n * ns, sizeof(double));      // R⁻¹ C
	double *bv = (double *)malloc((size_t)np * sizeof(double));          // B (ポートごとに同じ)
	d_complex_t *ev = (d_complex_t *)malloc((size_t)nh * sizeof(d_complex_t));
	static const double off[] = {0, 0.1, 0.3, 0.6, 1, 1.7, 3, 5, 10, 20, 50, 100, 300, 1000};
	const int noff = (int)(sizeof(off) / sizeof(off[0]));
	double *ws = (double *)malloc((size_t)(nh + (2 * noff * np) + 2) * sizeof(double));
	int nv = 0;

	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			const double *u = &x[(size_t)((i * n) + j) * nl], *ut = &x[(size_t)((j * n) + i) * nl];
			if (sp) {
				for (int q = 0; q < np; q++) cm[(i * ns) + (j * np) + q] = u[q];
				double t = (i == j) ? ((1 + lev) * (1 + lev)) : 0;
				for (int k = 0; k < n; k++) t -= x[((size_t)((k * n) + i) * nl) + np] * x[((size_t)((k * n) + j) * nl) + np];
				rc[(i * n) + j] = d_complex(t, 0);
				continue;
			}
			for (int q = 0; q < np; q++) cm[(i * ns) + (j * np) + q] = 0.5 * (u[q] + ut[q]);
			rc[(i * n) + j] = d_complex(u[np] + ut[np] + ((i == j) ? (2 * lev) : 0), 0);
		}
	}
	for (int q = 0; q < np; q++) bv[q] = (kind[q] == 0) ? 1 : ((kind[q] == 1) ? 2 : 0);
	if (cinv(rc, n, wk)) nv = -1;
	if (nv == 0) {
		// S : dc = Dᵀ C、rcm = R⁻¹ Dᵀ C
		double *dc = NULL;
		if (sp) {
			dc = (double *)calloc((size_t)n * ns, sizeof(double));
			for (int i = 0; i < n; i++) {
				for (int j = 0; j < n; j++) {
					for (int b = 0; b < ns; b++) dc[(i * ns) + b] += x[((size_t)((j * n) + i) * nl) + np] * cm[(j * ns) + b];
				}
			}
		}
		const double *cr = sp ? dc : cm;
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < n; j++) {
				for (int b = 0; b < ns; b++) rcm[(i * ns) + b] += rc[(i * n) + j].r * cr[(j * ns) + b];
			}
		}
		// 状態 (ポート j、極 q) = j*np + q
		for (int a = 0; a < ns; a++) {
			const int pa = a / np, qa = a % np;
			for (int b = 0; b < ns; b++) {
				const int pb = b / np, qb = b % np;
				double cc = 0;
				for (int i = 0; i < n; i++) cc += cr[(i * ns) + a] * rcm[(i * ns) + b];
				for (int i = 0; sp && (i < n); i++) cc += cm[(i * ns) + a] * cm[(i * ns) + b];
				double aab = 0, aba = 0;           // A(a, b)、A(b, a)
				if (pa == pb) {
					if (qa == qb) aab = aba = pole[qa].r;
					else if ((kind[qa] == 1) && (qb == qa + 1)) {
						aab = pole[qa].i;
						aba = -pole[qa].i;
					}
					else if ((kind[qb] == 1) && (qa == qb + 1)) {
						aab = -pole[qb].i;
						aba = pole[qb].i;
					}
				}
				// sg : S では B の側の項の符号が Y と逆になる
				const double sg = sp ? -1 : 1;
				h[((size_t)a * nh) + b] = aab - (sg * bv[qa] * rcm[(pa * ns) + b]);
				h[((size_t)a * nh) + ns + b] = -sg * bv[qa] * rc[(pa * n) + pb].r * bv[qb];
				h[((size_t)(ns + a) * nh) + b] = sg * cc;
				h[((size_t)(ns + a) * nh) + ns + b] = -aba + (sg * rcm[(pb * ns) + a] * bv[qb]);
			}
		}
		free(dc);
		// 対角ブロックの尺度の比で釣り合わせる (相似変換なので固有値は同じ)
		double m12 = 0, m21 = 0;
		for (int a = 0; a < ns; a++) {
			for (int b = 0; b < ns; b++) {
				if (fabs(h[((size_t)a * nh) + ns + b]) > m12) m12 = fabs(h[((size_t)a * nh) + ns + b]);
				if (fabs(h[((size_t)(ns + a) * nh) + b]) > m21) m21 = fabs(h[((size_t)(ns + a) * nh) + b]);
			}
		}
		const double bal = ((m12 > 0) && (m21 > 0)) ? sqrt(m21 / m12) : 1;
		for (int a = 0; a < ns; a++) {
			for (int b = 0; b < ns; b++) {
				h[((size_t)a * nh) + ns + b] *= bal;
				h[((size_t)(ns + a) * nh) + b] /= bal;
			}
		}
		if (eig_real(h, nh, ev)) nv = -1;
	}
	if (nv == 0) {
		int nw = 0;
		ws[nw++] = 0;
		for (int q = 0; q < nh; q++) {
			if ((ev[q].i > 0) && (fabs(ev[q].r) <= 1e-6 * (1 + d_abs(ev[q])))) ws[nw++] = ev[q].i;
		}
		for (int q = 0; q < np; q++) {
			for (int k = 0; k < 2 * noff; k++) {
				const double w = fabs(pole[q].i) + (((k % 2) ? -1 : 1) * off[k / 2] * pole[q].r);
				if ((kind[q] != 2) && (w > 0)) ws[nw++] = w;
			}
		}
		qsort(ws, (size_t)nw, sizeof(double), cmp_double);
		// 最後の区間は [ws, ∞)。w = ws + t/(1 − t) で t ∈ [0, 1) に写す
		for (int q = 0; q < nw; q++) {
			const int last = (q == nw - 1);
			const int m = last ? 33 : 9;
			double vb = 0, tb = 0, vm = 0;
			if (!last && (ws[q + 1] <= ws[q])) continue;
			for (int k = 0; k < m; k++) {
				const double t = (double)k / m;      // 左端を含む (右端は次の区間が見る)
				const double w = last ? (ws[q] + (t / (1 - t))) : (ws[q] + ((ws[q + 1] - ws[q]) * t));
				const double v = vf_gmin(sp, w, n, np, pole, kind, x, phi, g, NULL);
				if ((k == 0) || (v < vb)) {
					vb = v;
					tb = t;
				}
				if ((k == 0) || (v > vm)) vm = v;
			}
			double wb = last ? (ws[q] + (tb / (1 - tb))) : (ws[q] + ((ws[q + 1] - ws[q]) * tb));
			// 黄金分割で最小点を詰める。試料が全部正でも、間に狭い違反があり得る (実際に
			// 踏んだ) ので、区間の中で大きく落ち込んでいれば詰める
			if ((vb < -lev) || ((vb < 0.3 * vm) && (!sp || (vm > lev)))) {
				double lo = tb - (1.0 / m), hi = tb + (1.0 / m);
				if (lo < 0) lo = 0;
				if (hi > 1 - 1e-9) hi = last ? (1 - 1e-9) : 1;
				for (int it = 0; it < 30; it++) {
					const double t1 = hi - (0.6180339887498949 * (hi - lo)), t2 = lo + (0.6180339887498949 * (hi - lo));
					const double w1 = last ? (ws[q] + (t1 / (1 - t1))) : (ws[q] + ((ws[q + 1] - ws[q]) * t1));
					const double w2 = last ? (ws[q] + (t2 / (1 - t2))) : (ws[q] + ((ws[q + 1] - ws[q]) * t2));
					const double v1 = vf_gmin(sp, w1, n, np, pole, kind, x, phi, g, NULL);
					const double v2 = vf_gmin(sp, w2, n, np, pole, kind, x, phi, g, NULL);
					if (v1 < vb) {
						vb = v1;
						wb = w1;
					}
					if (v2 < vb) {
						vb = v2;
						wb = w2;
					}
					if (v1 < v2) hi = t2;
					else lo = t1;
				}
				if ((vb < -lev) && (nv < VF_MAXVIOL - 2)) wv[nv++] = wb;
			}
			if (vb < *gmin) {
				*gmin = vb;
				*wmin = wb;
			}
		}
		// 端点 w = 0 と w → ∞
		for (int k = 0; k < 2; k++) {
			const double w = k ? -1 : 0;
			const double v = vf_gmin(sp, w, n, np, pole, kind, x, phi, g, NULL);
			if (v < -lev) wv[nv++] = w;
			if (v < *gmin) {
				*gmin = v;
				*wmin = w;
			}
		}
	}
	free(phi);
	free(g);
	free(rc);
	free(wk);
	free(h);
	free(cm);
	free(rcm);
	free(bv);
	free(ev);
	free(ws);
	return nv;
}

// min ½ λᵀKλ − rᵀλ、λ >= 0 (K [nc x nc]、行間隔 ld) を有効制約法で解く。
// lam は前回の解を渡すと出発点に使う。制約の違反が eps 以下になれば終わる。失敗で 1
static int vf_dual(const double *k, int ld, const double *r, int nc, double eps, double *lam)
{
	int *set = (int *)malloc((size_t)nc * sizeof(int));      // λ > 0 の添字
	char *in = (char *)calloc((size_t)nc, 1);
	double *l = (double *)malloc((size_t)nc * nc * sizeof(double));
	double *y = (double *)malloc((size_t)nc * sizeof(double));
	double *sd = (double *)malloc((size_t)nc * sizeof(double));
	int np = 0, err = 1;
	for (int a = 0; a < nc; a++) {
		sd[a] = 1 / sqrt(k[((size_t)a * ld) + a]);
		if (lam[a] > 0) {
			in[a] = 1;
			set[np++] = a;
		}
	}
	for (int it = 0; it < (20 * nc) + 100; it++) {
		// 有効な制約を等式として解く (対角を 1 に規格化、ほぼ重複した制約のために微小な対角を足す)
		for (int a = 0; a < np; a++) {
			const int ia = set[a];
			double t = r[ia] * sd[ia];
			for (int b = 0; b <= a; b++) {
				double u = (k[((size_t)ia * ld) + set[b]] * sd[ia] * sd[set[b]]) + ((a == b) ? 1e-12 : 0);
				for (int c = 0; c < b; c++) u -= l[(a * nc) + c] * l[(b * nc) + c];
				l[(a * nc) + b] = (a == b) ? sqrt((u > 1e-15) ? u : 1e-15) : (u / l[(b * nc) + b]);
			}
			for (int b = 0; b < a; b++) t -= l[(a * nc) + b] * y[b];
			y[a] = t / l[(a * nc) + a];
		}
		double al = 1;
		int drop = 0;
		for (int a = np - 1; a >= 0; a--) {
			for (int b = a + 1; b < np; b++) y[a] -= l[(b * nc) + a] * y[b];
			y[a] /= l[(a * nc) + a];
		}
		for (int a = 0; a < np; a++) {
			const double q = y[a] * sd[set[a]];
			if (q <= 0) {
				const double t = lam[set[a]] / (lam[set[a]] - q);
				if (!drop || (t < al)) al = t;
				drop = 1;
			}
		}
		if (drop && !(al >= 0)) al = 0;
		int m = 0;
		for (int a = 0; a < np; a++) {
			const int ia = set[a];
			const double q = y[a] * sd[ia];
			const double ln = lam[ia] + (al * (q - lam[ia]));
			if (drop && (q <= 0) && (ln <= 1e-14 * (fabs(q) + lam[ia]))) {
				lam[ia] = 0;
				in[ia] = 0;
			}
			else {
				lam[ia] = (ln > 0) ? ln : 0;
				set[m++] = ia;
			}
		}
		np = m;
		if (drop) continue;
		// 最も破れている制約を 1 本加える
		double best = eps;
		int add = -1;
		for (int a = 0; a < nc; a++) {
			if (in[a]) continue;
			double t = r[a];
			for (int b = 0; b < np; b++) t -= k[((size_t)a * ld) + set[b]] * lam[set[b]];
			if (t > best) {
				best = t;
				add = a;
			}
		}
		if (add < 0) {
			err = 0;
			break;
		}
		in[add] = 1;
		set[np++] = add;
	}
	free(set);
	free(in);
	free(l);
	free(y);
	free(sd);
	return err;
}

// s の係数 e の対称部の最小固有値 (g [n x n] は作業域、v != NULL なら固有ベクトル)
static double vf_emin(int n, int np, const double *x, double *g, double *v)
{
	const int nl = np + 2;
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			g[(i * n) + j] = 0.5 * (x[((size_t)((i * n) + j) * nl) + np + 1] + x[((size_t)((j * n) + i) * nl) + np + 1]);
		}
	}
	return sym_eig(g, n, v);
}

// 切除平面法による留数・定数項の修正 (x を上書き)。反復回数を返す (失敗で −1)
// wk [nk] は周波数の重み (NULL = 一様。全要素に共通なので W は要素ごとに同じまま)
static int vf_enforce(int sp, int recip, int n, int np, int nk, const d_complex_t *sk, const double *wk, const d_complex_t *pole, const int *kind,
	double *x, double tol)
{
	const int nl = np + (sp ? 1 : 2), nb = nl, nn = n * n;      // 動かすのは c、d と (Y / Z なら) e
	const int maxit = 100, maxc = 1500;
	double *l = (double *)calloc((size_t)nb * nb, sizeof(double));       // 正規化した W の Cholesky 因子
	double *sc = (double *)calloc((size_t)nb, sizeof(double));
	double *z = (double *)malloc((size_t)maxc * 2 * nb * sizeof(double));    // L⁻¹ S φ_a の実部・虚部
	d_complex_t *vv = (d_complex_t *)malloc((size_t)maxc * nn * sizeof(d_complex_t));    // 重み P_a
	double *sg = (double *)malloc((size_t)n * sizeof(double));
	d_complex_t *pm = (d_complex_t *)malloc((size_t)n * nn * sizeof(d_complex_t));
	double *rhs = (double *)malloc((size_t)maxc * sizeof(double));
	double *lam = (double *)calloc((size_t)maxc, sizeof(double));
	double *kk = (double *)malloc((size_t)maxc * maxc * sizeof(double));
	double *x0 = (double *)malloc((size_t)n * n * nl * sizeof(double));
	double *g = (double *)malloc((size_t)n * n * sizeof(double));
	double *ve = (double *)malloc((size_t)n * n * sizeof(double));
	double *dx = (double *)malloc((size_t)nb * sizeof(double));
	d_complex_t *phi = (d_complex_t *)malloc((size_t)nb * sizeof(d_complex_t));
	memcpy(x0, x, (size_t)n * n * nl * sizeof(double));

	for (int k = 0; k < nk; k++) {
		vf_basis(sk[k], pole, kind, np, phi);
		phi[np] = d_complex(1, 0);
		if (!sp) phi[np + 1] = sk[k];
		for (int a = 0; (wk != NULL) && (a < nb); a++) phi[a] = d_rmul(wk[k], phi[a]);
		for (int a = 0; a < nb; a++) {
			for (int b = 0; b <= a; b++) l[(a * nb) + b] += (phi[a].r * phi[b].r) + (phi[a].i * phi[b].i);
		}
	}
	for (int a = 0; a < nb; a++) sc[a] = 1 / sqrt(l[(a * nb) + a]);
	for (int a = 0; a < nb; a++) {
		for (int b = 0; b <= a; b++) {
			double t = (l[(a * nb) + b] * sc[a] * sc[b]) + ((a == b) ? 1e-10 : 0);
			for (int c = 0; c < b; c++) t -= l[(a * nb) + c] * l[(b * nb) + c];
			l[(a * nb) + b] = (a == b) ? sqrt((t > 1e-14) ? t : 1e-14) : (t / l[(b * nb) + b]);
		}
	}

	int nc = 0, ret = -1;
	double wv[VF_MAXVIOL];
	for (int it = 0; it <= maxit; it++) {
		double gm = 0, wm = 0;
		const int nv = vf_violation(sp, n, np, pole, kind, x, tol, wv, &gm, &wm);
		if (nv < 0) break;
		ret = it;
		const int ebad = !sp && (vf_emin(n, np, x, g, NULL) < -tol);
		if (((nv == 0) && !ebad) || (it == maxit)) break;
		// 効いていない制約を捨てて場所を空ける (目的関数が狭義凸なので最適値は変わらない)
		if (nc > maxc / 2) {
			int m = 0;
			for (int a = 0; a < nc; a++) {
				if (lam[a] <= 0) continue;
				if (m != a) {
					memcpy(&z[(size_t)m * 2 * nb], &z[(size_t)a * 2 * nb], (size_t)2 * nb * sizeof(double));
					memcpy(&vv[(size_t)m * nn], &vv[(size_t)a * nn], (size_t)nn * sizeof(d_complex_t));
					rhs[m] = rhs[a];
					lam[m] = lam[a];
					for (int b = 0; b < nc; b++) kk[((size_t)m * maxc) + b] = kk[((size_t)a * maxc) + b];
					for (int b = 0; b < nc; b++) kk[((size_t)b * maxc) + m] = kk[((size_t)b * maxc) + a];
				}
				m++;
			}
			for (int a = m; a < nc; a++) lam[a] = 0;
			nc = m;
		}
		// 同じ落ち込みを分け合う隣の区間は、極小の点だけを制約にする
		double val[VF_MAXVIOL];
		for (int q = 0; q < nv; q++) val[q] = vf_gmin(sp, wv[q], n, np, pole, kind, x, phi, g, NULL);
		const int nc0 = nc;
		// q = nv は s の係数 e の制約 vᵀ e v >= 0
		for (int q = 0; q < nv + (ebad ? 1 : 0); q++) {
			const int eq = (q == nv);
			if (!eq && (q > 0) && (val[q - 1] < val[q])) continue;
			if ((q < nv - 1) && (val[q + 1] < val[q])) continue;
			// 違反している固有値 (特異値) ごとに制約を 1 本
			if (eq) vf_emin(n, np, x, g, ve);
			else if (sp) vf_sigma(wv[q], n, np, pole, kind, x, phi, sg, pm);
			else vf_gmin(0, wv[q], n, np, pole, kind, x, phi, g, ve);
			for (int e = 0; (e < n) && (nc < maxc); e++) {
				if ((sp ? (1 - sg[e]) : g[(e * n) + e]) >= -0.5 * tol) continue;
				double *zr = &z[(size_t)nc * 2 * nb], *zi = &zr[nb];
				d_complex_t *vc = &vv[(size_t)nc * nn];
				for (int i = 0; i < n; i++) {
					for (int j = 0; j < n; j++) {
						const d_complex_t *pe = &pm[e * nn];
						if (!sp) vc[(i * n) + j] = d_complex(ve[(i * n) + e] * ve[(j * n) + e], 0);
						else if (recip) vc[(i * n) + j] = d_rmul(0.5, d_add(pe[(i * n) + j], pe[(j * n) + i]));
						else vc[(i * n) + j] = pe[(i * n) + j];
					}
				}
				// 制約 (S なら 1 +) Re Σ P_ij (x0 + Δx)_ij·φ >= 0
				double t = sp ? 1 : 0;
				for (int b = 0; b < nb; b++) {
					// s e は有限の w で純虚数なので、実の重みの G(w) には効かない
					d_complex_t f = d_complex(0, 0);
					if (eq) f.r = (b == np + 1) ? 1 : 0;
					else if (b == np) f.r = 1;
					else if ((b < np) && (wv[q] >= 0)) f = phi[b];
					for (int m = 0; m < nn; m++) t += ((vc[m].r * f.r) - (vc[m].i * f.i)) * x0[((size_t)m * nl) + b];
					zr[b] = f.r * sc[b];
					zi[b] = f.i * sc[b];
				}
				rhs[nc] = -t;
				for (int b = 0; b < nb; b++) {
					for (int c = 0; c < b; c++) {
						zr[b] -= l[(b * nb) + c] * zr[c];
						zi[b] -= l[(b * nb) + c] * zi[c];
					}
					zr[b] /= l[(b * nb) + b];
					zi[b] /= l[(b * nb) + b];
				}
				for (int c = 0; c <= nc; c++) {
					const d_complex_t *vd = &vv[(size_t)c * nn];
					const double *yr = &z[(size_t)c * 2 * nb], *yi = &yr[nb];
					double prr = 0, pri = 0, pir = 0, pii = 0, zrr = 0, zri = 0, zir = 0, zii = 0;
					for (int m = 0; m < nn; m++) {
						prr += vc[m].r * vd[m].r;
						pri += vc[m].r * vd[m].i;
						pir += vc[m].i * vd[m].r;
						pii += vc[m].i * vd[m].i;
					}
					for (int b = 0; b < nb; b++) {
						zrr += zr[b] * yr[b];
						zri += zr[b] * yi[b];
						zir += zi[b] * yr[b];
						zii += zi[b] * yi[b];
					}
					kk[((size_t)nc * maxc) + c] = kk[((size_t)c * maxc) + nc] = (prr * zrr) - (pri * zri) - (pir * zir) + (pii * zii);
				}
				nc++;
			}
		}
		if (nc == nc0) break;
		if (vf_dual(kk, maxc, rhs, nc, 0.1 * tol, lam)) {
			ret = -1;
			break;
		}
		// x = x0 + Δx
		memcpy(x, x0, (size_t)n * n * nl * sizeof(double));
		for (int i = 0; i < n; i++) {
			for (int j = 0; j < n; j++) {
				for (int b = 0; b < nb; b++) dx[b] = 0;
				for (int a = 0; a < nc; a++) {
					if (lam[a] <= 0) continue;
					const d_complex_t f = d_rmul(lam[a], vv[((size_t)a * nn) + (i * n) + j]);
					const double *zr = &z[(size_t)a * 2 * nb], *zi = &zr[nb];
					for (int b = 0; b < nb; b++) dx[b] += (f.r * zr[b]) - (f.i * zi[b]);
				}
				for (int b = nb - 1; b >= 0; b--) {
					for (int c = b + 1; c < nb; c++) dx[b] -= l[(c * nb) + b] * dx[c];
					dx[b] /= l[(b * nb) + b];
				}
				for (int b = 0; b < nb; b++) x[((size_t)((i * n) + j) * nl) + b] += dx[b] * sc[b];
			}
		}
	}
	free(l);
	free(sc);
	free(z);
	free(vv);
	free(sg);
	free(pm);
	free(rhs);
	free(lam);
	free(kk);
	free(x0);
	free(g);
	free(ve);
	free(dx);
	free(phi);
	return ret;
}

// 全周波数での λmin(G) の最小値。失敗で 1
static int vf_worst(int sp, int n, int np, const d_complex_t *pole, const int *kind, const double *x,
	double tol, double *gmin, double *wmin)
{
	double wv[VF_MAXVIOL];
	*gmin = 1e300;
	*wmin = 0;
	// 見つかった最小値を次の水準にして、下回る区間が無くなるまで繰り返す
	double lev = tol;
	for (int it = 0; it < 50; it++) {
		const int nv = vf_violation(sp, n, np, pole, kind, x, lev, wv, gmin, wmin);
		if (nv < 0) return 1;
		if (nv == 0) return 0;
		lev = tol - *gmin;
	}
	return 1;
}

static int vf_passive(const peec_t *p, const d_complex_t *hs, const d_complex_t *sk,
	const d_complex_t *pole, const int *kind, double *x, double w0, FILE *fp_log)
{
	const int n = p->nport, nk = p->nfreq, np = p->vfnp;
	const int sp = (p->vfpar == 'S'), nl = np + (sp ? 1 : 2);
	const int zp = (p->vfpar == 'Z');
	const char *ud = zp ? "ohm" : "S", *ue = zp ? "H" : "F";      // d、e の単位
	double ymax = 0;
	const int recip = !vf_recip(hs, n, nk, p->vfpar, sp ? NULL : "vfpassive", &ymax);
	if (!sp && !recip) return 1;
	if (ymax <= 0) ymax = 1;
	const double tol = 1e-7 * (sp ? 1 : ymax);

	double gmin, wmin;
	if (vf_worst(sp, n, np, pole, kind, x, tol, &gmin, &wmin)) {
		printf("%s\n", "*** vfpassive : the passivity test did not converge");
		return 1;
	}
	double *g = (double *)malloc((size_t)n * n * sizeof(double));
	double emin = sp ? 0 : vf_emin(n, np, x, g, NULL);

	const int bad = (gmin < -tol) || (emin < -tol);
	char at[48];
	if (wmin < 0) snprintf(at, sizeof(at), "f -> infinity");
	else snprintf(at, sizeof(at), "%.6e Hz", wmin * w0 / (2 * PI));
	if (sp) fprintf(fp_log, "vfpassive : max singular value of S = %.9f at %s -> %s\n", 1 - gmin, at, bad ? "NOT passive" : "passive");
	else fprintf(fp_log, "vfpassive : min eigenvalue of Re %c = %.9e %s at %s (%.3e of max |%c|), min eigenvalue of e = %.6e %s -> %s\n",
		p->vfpar, gmin, ud, at, gmin / ymax, p->vfpar, emin / w0, ue, bad ? "NOT passive" : "passive");
	if (p->vfpassive == 1) {
		if (bad && sp) {
			printf("*** warning : the rational model of S is not passive (max singular value = %.6f at %s)\n", 1 - gmin, at);
		}
		else if (bad) {
			printf("*** warning : the rational model of %c is not passive (min eigenvalue of Re %c = %.3e %s at %s)\n",
				p->vfpar, p->vfpar, gmin, ud, at);
		}
		free(g);
		return 0;
	}

	// 受動化
	double *x0 = (double *)malloc((size_t)n * n * nl * sizeof(double));
	memcpy(x0, x, (size_t)n * n * nl * sizeof(double));
	// 当てはめの丸めで残る非対称をならす (検査は対称部で行うので、片側だけを使う
	// netlist でも同じモデルになるようにする)
	for (int i = 0; recip && (i < n); i++) {
		for (int j = 0; j < i; j++) {
			double *u = &x[(size_t)((i * n) + j) * nl], *ut = &x[(size_t)((j * n) + i) * nl];
			for (int q = 0; q < nl; q++) u[q] = ut[q] = 0.5 * (u[q] + ut[q]);
		}
	}
	int nit = 0;
	if (bad) {
		// vfweight = 1 なら変化の重みを 1/(その周波数の |H_ij| の二乗平均の平方根) にする
		double *wk = NULL;
		if (p->vfweight) {
			wk = (double *)malloc((size_t)nk * sizeof(double));
			for (int k = 0; k < nk; k++) {
				double t = 0;
				for (int m = 0; m < n * n; m++) t += d_norm(hs[((size_t)m * nk) + k]) / (n * n);
				wk[k] = 1 / fmax(sqrt(t), 1e-9 * ymax);
			}
		}
		nit = vf_enforce(sp, recip, n, np, nk, sk, wk, pole, kind, x, tol);
		free(wk);
		if ((nit < 0) || vf_worst(sp, n, np, pole, kind, x, tol, &gmin, &wmin)) {
			printf("%s\n", "*** vfpassive : the passivity enforcement failed");
			free(g);
			free(x0);
			return 1;
		}
		if (!sp) emin = vf_emin(n, np, x, g, NULL);
	}
	free(g);
	// 残り (検査の許容 tol を含む) は一様なコンダクタンス・容量で持ち上げる
	// (Z なら各ポートに直列の抵抗・インダクタンス、S はモデル全体を 1/(1 + dd) に縮める)
	const double dd = (gmin < tol) ? (tol - gmin) : 0;
	const double de = (emin < 0) ? -emin : 0;
	for (int q = 0; sp && (q < n * n * nl); q++) x[q] /= 1 + dd;
	for (int i = 0; !sp && (i < n); i++) {
		x[((size_t)((i * n) + i) * nl) + np] += dd;
		x[((size_t)((i * n) + i) * nl) + np + 1] += de;
	}
	double dmax = 0;
	d_complex_t *phi = (d_complex_t *)malloc((size_t)np * sizeof(d_complex_t));
	for (int k = 0; k < nk; k++) {
		vf_basis(sk[k], pole, kind, np, phi);
		for (int m = 0; m < n * n; m++) {
			const double *u = &x[(size_t)m * nl], *u0 = &x0[(size_t)m * nl];
			d_complex_t v = d_complex(u[np] - u0[np], sp ? 0 : ((u[np + 1] - u0[np + 1]) * sk[k].i));
			for (int q = 0; q < np; q++) v = d_add(v, d_rmul(u[q] - u0[q], phi[q]));
			if (!(d_abs(v) <= dmax)) dmax = d_abs(v);
		}
	}
	free(phi);
	free(x0);
	if (sp) fprintf(fp_log, "vfpassive : enforced in %d iterations, uniform scaling 1 - %.3e, max change of S in the band = %.3e of max |S|\n",
		nit, dd / (1 + dd), dmax / ymax);
	else fprintf(fp_log, "vfpassive : enforced in %d iterations, uniform %s %.6e %s, %.6e %s, max change of %c in the band = %.3e of max |%c|\n",
		nit, zp ? "series" : "shunt", dd, ud, de / w0, ue, p->vfpar, dmax / ymax, p->vfpar);
	if (!(dmax <= 0.01 * ymax)) {
		printf("*** warning : vfpassive changed %c by %.1f%% of max |%c| (try another number of poles or a wider sweep)\n",
			p->vfpar, 100 * dmax / ymax, p->vfpar);
	}
	return 0;
}

// Y の有理モデルを R / L / C のサブサーキットに書く (vfspice = 1)
// 端子 i と j の間の枝は −Y_ij、端子 i と基準の間の枝は Σ_j Y_ij。枝ごとに
//   d          : 抵抗 1/d、  s e : 容量 e
//   実の極     : r/(s − a) = 1/(sL + R)、L = 1/r、R = −a/r
//   共役対     : (b1 s + b0)/(s² + a1 s + a0) = 1/(sL + R + 1/(sC + G))
// を並列にする。素子の値は負になり得る (受動化は vfpassive = 2)。
// 書いた素子の値から Y を組み直し、近似式・掃引値との差をログに出す。
static int vf_spice(const peec_t *p, const d_complex_t *hs, const d_complex_t *sk,
	const d_complex_t *pole, const int *kind, const double *x, double w0, FILE *fp_log)
{
	const int n = p->nport, nk = p->nfreq, np = p->vfnp, nl = np + 2;
	double ymax = 0;
	if (vf_recip(hs, n, nk, 'Y', "vfspice", &ymax)) return 1;
	FILE *fp = fopen(FN_VFCIR, "w");
	if (fp == NULL) {
		printf("*** %s open error\n", FN_VFCIR);
		return 1;
	}
	fprintf(fp, "* OpenPEEC rational macromodel (vector fitting of Y, %d poles)\n", np);
	fprintf(fp, "* title : %s\n", p->title);
	fprintf(fp, "* fitted band : %.6e - %.6e Hz (not valid outside%s)\n",
		freq_at(p, 0), freq_at(p, nk - 1), (p->vfpassive == 2) ? "; made passive" : "; passivity is not enforced");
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
	const int isv = (p->vfpar == 'V');         // 平面波の誘起電圧 : npt × 1
	const int ncol = isv ? 1 : npt;
	const int nm = npt * ncol;
	const int nk = p->nfreq;
	const int np = p->vfnp;
	const int usee = (p->vfpar != 'S');
	const double w0 = 2 * PI * freq_at(p, nk - 1);
	const d_complex_t *src = (p->vfpar == 'S') ? p->smat : p->zmat;

	// データ hs[m][k] (m = i*ncol + j) と規格化した s_k = j ω_k / ω0
	d_complex_t *hs = (d_complex_t *)malloc((size_t)nm * nk * sizeof(d_complex_t));
	d_complex_t *sk = (d_complex_t *)malloc((size_t)nk * sizeof(d_complex_t));
	d_complex_t *tmp = (d_complex_t *)malloc((size_t)nm * sizeof(d_complex_t));
	d_complex_t *wk = (d_complex_t *)malloc((size_t)nm * sizeof(d_complex_t));
	const double tadv = isv ? pw_advance(p) : 0;     // 波面が導体に届く時刻を t = 0 にする
	int err = 0;
	for (int k = 0; k < nk; k++) {
		sk[k] = d_complex(0, 2 * PI * freq_at(p, k) / w0);
		const double pa = -2 * PI * freq_at(p, k) * tadv;
		for (int q = 0; q < nm; q++) {
			tmp[q] = isv ? d_mul(p->voc[((size_t)q * nk) + k], d_complex(cos(pa), sin(pa))) : src[ZIDX(p, k, 0, 0) + q];
		}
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
	// 重み 1/|H| (0 に近い値は全体の最大の 1e-9 倍で頭打ち)
	double *wt = NULL;
	if (p->vfweight) {
		double hmax = 0;
		for (size_t q = 0; q < (size_t)nm * nk; q++) {
			if (d_abs(hs[q]) > hmax) hmax = d_abs(hs[q]);
		}
		if (hmax <= 0) hmax = 1;
		wt = (double *)malloc((size_t)nm * nk * sizeof(double));
		for (size_t q = 0; q < (size_t)nm * nk; q++) {
			const double v = d_abs(hs[q]);
			wt[q] = 1 / ((v > 1e-9 * hmax) ? v : (1e-9 * hmax));
		}
		fprintf(fp_log, "  weight = 1/|%c| (least squares of the relative error)\n", p->vfpar);
	}
	double sse = 0, maxe = 0;
	for (int it = 1; it <= p->vfiter; it++) {
		if (vf_poles(nk, nm, hs, sk, wt, pole, kind, np, usee)) {
			printf("%s\n", "*** vectfit : eigenvalue iteration did not converge");
			err = 1;
			break;
		}
		sse = vf_residues(nk, nm, hs, sk, wt, pole, kind, np, usee, x, &maxe);
		const double rms = sqrt(sse / ((double)nm * nk));
		fprintf(fp_log, "  %5d       %.6e    %.6e\n", it, rms, (hrms > 0) ? (rms / hrms) : 0);
	}
	free(wt);
	if (err) {
		free(hs);
		free(sk);
		free(x);
		return 1;
	}
	const double rms = sqrt(sse / ((double)nm * nk));
	double maxr = 0;              // 重み付きのとき : 相対誤差の最大値 (ログ用、受動化の前)
	for (int k = 0; p->vfweight && (k < nk); k++) {
		d_complex_t phi[VF_MAXPOLE];
		vf_basis(sk[k], pole, kind, np, phi);
		for (int m = 0; m < nm; m++) {
			const double *u = &x[(size_t)m * nl];
			const d_complex_t hv = hs[((size_t)m * nk) + k];
			d_complex_t v = d_complex(u[np], 0);
			if (usee) v = d_add(v, d_rmul(u[np + 1], sk[k]));
			for (int n = 0; n < np; n++) v = d_add(v, d_rmul(u[n], phi[n]));
			if (d_abs(hv) > 0) maxr = fmax(maxr, d_abs(d_sub(v, hv)) / d_abs(hv));
		}
	}
	if (p->vfpassive && vf_passive(p, hs, sk, pole, kind, x, w0, fp_log)) {
		free(hs);
		free(sk);
		free(x);
		return 1;
	}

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
	if (isv) {
		fprintf(fp, "advance,0,0,0,%.15e,0\n", tadv);
		fprintf(fp_log, "  t = 0 : the wavefront reaches the conductors (%.6e s before the origin)\n", tadv);
	}
	fprintf(fp_log, "  pole      Re[1/s]             Im[rad/s]           f = |Im|/2pi [Hz]\n");
	for (int n = 0; n < np; n++) {
		const d_complex_t a = d_rmul(w0, pole[n]);
		fprintf(fp, "pole,0,0,%d,%.15e,%.15e\n", n + 1, a.r, a.i);
		fprintf(fp_log, "  %4d  %+.10e  %+.10e  %.6e\n", n + 1, a.r, a.i, fabs(a.i) / (2 * PI));
	}
	for (int i = 0; i < npt; i++) {
		for (int j = 0; j < ncol; j++) {
			const int jc = isv ? 0 : (j + 1);
			const double *xm = &x[(size_t)((i * ncol) + j) * nl];
			for (int n = 0; n < np; n++) {
				d_complex_t r;
				if (kind[n] == 0) r = d_complex(xm[n], 0);
				else if (kind[n] == 1) r = d_complex(xm[n], xm[n + 1]);
				else r = d_complex(xm[n - 1], -xm[n]);
				r = d_rmul(w0, r);
				fprintf(fp, "residue,%d,%d,%d,%.15e,%.15e\n", i + 1, jc, n + 1, r.r, r.i);
			}
			fprintf(fp, "d,%d,%d,0,%.15e,0\n", i + 1, jc, xm[np]);
			fprintf(fp, "e,%d,%d,0,%.15e,0\n", i + 1, jc, usee ? (xm[np + 1] / w0) : 0.0);
		}
	}
	fclose(fp);
	fprintf(fp_log, "vectfit : %c, %d poles, rms error = %.6e (relative %.6e), max error = %.6e\n",
		p->vfpar, np, rms, (hrms > 0) ? (rms / hrms) : 0, maxe);
	if (p->vfweight) fprintf(fp_log, "vectfit : weight 1/|%c|, max relative error = %.6e\n", p->vfpar, maxr);
	if (p->vfspice) err = vf_spice(p, hs, sk, pole, kind, x, w0, fp_log);
	if (!err && p->vftran) err = output_vftran(p, FN_VFTRAN, ncol, pole, kind, x, nl, w0, fp_log);

	free(hs);
	free(sk);
	free(x);
	return err;
}
