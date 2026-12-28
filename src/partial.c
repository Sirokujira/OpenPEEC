/*
partial.c

幾何二重積分 (Neumann 積分) と部分インダクタンス

  I(s1,s2) = ∬ exp(-j k R) / R dl1 dl2,  R = sqrt(|dr|^2 + a^2)  (細線縮約カーネル)
  Lp(s1,s2) = (mu0/4pi) (t1・t2) I     … 部分インダクタンス
  P(c1,c2)  = I / (4 pi eps0 L1 L2)    … 電位係数 (potential.c で使用)

k = 0 (準静的) では I は実数で、次の解析式・数値積分で評価する :
- 自己       : 平行フィラメント閉形式 (距離 = 等価半径 a)
- 平行区間   : 解析式 (距離を sqrt(perp^2 + a^2) に正則化)
- 一般       : 8 点 Gauss-Legendre (中心間距離が長さの 2 倍以下なら内側は解析式、
               外側は適応分割 : skew_pair)
- 遠方       : 中点での 2 次の展開

k > 0 (遅延あり) では特異性抽出を使う :
  I = I_static + ∬ (exp(-j k R) - 1) / R
第 2 項は R -> 0 で -jk に収束する正則な被積分関数なので、解析式を保ったまま
Gauss 求積で安全に評価できる。

全ての項で同一のカーネル (距離を等価半径 a で正則化) を使うことにより
sum_ij I_ij = I_self(全長) が厳密に成立する (CLAUDE.md の不変条件)。
*/

#include "peec.h"

// 多角形セルの外側求積で 7 点則を使う距離 (セル寸法の何倍まで)。
// これを超えたら 3 点則に落とす (内側が解析的に厳密なので遠方では十分)。
#define POLY_R7 5.0

// 8 点 Gauss-Legendre ([-1,1])
static const double xg8[8] = {
	-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
	 0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363};
static const double wg8[4] = {
	 0.1012285362903763,  0.2223810344533745,  0.3137066458778873,  0.3626837833783620};
// (対称なので重みは 4 個 : wg8[i] と wg8[7-i] が等しい)
static double weight8(int i)
{
	return (i < 4) ? wg8[i] : wg8[7 - i];
}

static double dot3(const double *a, const double *b)
{
	return (a[0] * b[0]) + (a[1] * b[1]) + (a[2] * b[2]);
}

// 平行フィラメントの原始関数 (偶関数)
static double fpar(double x, double d)
{
	return (x * asinh(x / d)) - sqrt((x * x) + (d * d));
}

// 自己二重積分 : ∬ dl dl' / sqrt((l-l')^2 + a^2)
double neumann_self(double l, double a)
{
	return 2 * ((l * asinh(l / a)) - sqrt((l * l) + (a * a)) + a);
}

// 数値積分の共通ループ。mode = 0 : 静的核 1/R、mode = 1 : 遅延補正 (exp(-jkR)-1)/R
static d_complex_t gauss_kernel(const seg_t *s1, const seg_t *s2,
	double aeff, double kw, int nsub, int mode)
{
	const double a2 = aeff * aeff;
	double sumr = 0, sumi = 0;

	for (int i1 = 0; i1 < nsub; i1++) {
	for (int i2 = 0; i2 < nsub; i2++) {
		for (int i = 0; i < 8; i++) {
			const double u = (i1 + (0.5 * (1 + xg8[i]))) / nsub;
			double q1[3];
			for (int c = 0; c < 3; c++) {
				q1[c] = s1->x1[c] + ((s1->x2[c] - s1->x1[c]) * u);
			}
			for (int j = 0; j < 8; j++) {
				const double v = (i2 + (0.5 * (1 + xg8[j]))) / nsub;
				const double dx = s2->x1[0] + ((s2->x2[0] - s2->x1[0]) * v) - q1[0];
				const double dy = s2->x1[1] + ((s2->x2[1] - s2->x1[1]) * v) - q1[1];
				const double dz = s2->x1[2] + ((s2->x2[2] - s2->x1[2]) * v) - q1[2];
				const double r = sqrt((dx * dx) + (dy * dy) + (dz * dz) + a2);
				const double w = weight8(i) * weight8(j);
				if (mode == 0) {
					sumr += w / r;
				}
				else {
					// (cos(kR) - 1 - j sin(kR)) / R : R -> 0 で -jk に収束する
					sumr += w * (cos(kw * r) - 1) / r;
					sumi -= w * sin(kw * r) / r;
				}
			}
		}
	}
	}

	// jacobian : (len1/2/nsub)(len2/2/nsub) を nsub^2 個の小領域について合計
	const double fac = s1->len * s2->len * 0.25 / ((double)nsub * nsub);

	return d_complex(fac * sumr, fac * sumi);
}

/*
平行でない近接した 2 区間の静的な二重積分。内側 (長いほうの区間 s2) は解析式 :

  ∫ dl2/R = asinh((L - u)/d) + asinh(u/d)    (u = 軸への射影、d^2 = 軸からの距離^2 + a^2)

これを外側の座標 z の関数とみると、特異点は複素平面の 3 組 c ± j b だけにある :
内側の両端点 (c = 外側の軸への射影、b^2 = 軸からの距離^2 + a^2) と、2 直線の最近点
(b = sqrt(間隔^2 + a^2)/sinθ)。外側の区間を、長さがどの特異点までの距離よりも短くなるまで
2 等分して 8 点 Gauss を使うと、間隔と長さの比によらず一定の精度 (~1e-10) になる。
平行の極限では最近点が無限遠へ去り、平行の解析式へ連続に移る。
*/
static double skew_eval(const double *o, const double *t1, const double *x, const double *t2,
	double len2, double a2, const double c[3], const double b2[3], double p, double q, int depth)
{
	const double h = q - p;
	for (int k = 0; (k < 3) && (depth < 60); k++) {
		const double g = (c[k] < p) ? (p - c[k]) : (c[k] > q) ? (c[k] - q) : 0;
		if ((g * g) + b2[k] < h * h) {
			const double m = 0.5 * (p + q);
			return skew_eval(o, t1, x, t2, len2, a2, c, b2, p, m, depth + 1)
			     + skew_eval(o, t1, x, t2, len2, a2, c, b2, m, q, depth + 1);
		}
	}
	double sum = 0;
	for (int i = 0; i < 8; i++) {
		const double z = p + (0.5 * h * (1 + xg8[i]));
		double e[3];
		for (int k = 0; k < 3; k++) e[k] = o[k] + (z * t1[k]) - x[k];
		const double u = dot3(e, t2), v = len2 - u;
		// 軸からの距離は外積で求める (|e|^2 - u^2 は桁落ちする)
		const double ex = (e[1] * t2[2]) - (e[2] * t2[1]);
		const double ey = (e[2] * t2[0]) - (e[0] * t2[2]);
		const double ez = (e[0] * t2[1]) - (e[1] * t2[0]);
		const double d2 = (ex * ex) + (ey * ey) + (ez * ez) + a2;
		// asinh の和を対数 1 つにまとめる。負の側は x + R = d^2/(R - x)
		const double ru = sqrt((u * u) + d2), rv = sqrt((v * v) + d2);
		const double w = (u < 0) ? ((v + rv) / (ru - u))
		               : (v < 0) ? ((u + ru) / (rv - v)) : (((u + ru) * (v + rv)) / d2);
		sum += weight8(i) * log(w);
	}
	return 0.5 * h * sum;
}

static double skew_pair(const seg_t *s1, const seg_t *s2, double aeff)
{
	// 外側は短いほう。同じ長さなら座標の辞書順で決め、引数の順序によらず同じ値にする
	double dif = s1->len - s2->len;
	for (int c = 0; (c < 6) && (dif == 0); c++) {
		dif = (c < 3) ? (s1->x1[c] - s2->x1[c]) : (s1->x2[c - 3] - s2->x2[c - 3]);
	}
	if (dif > 0) {
		const seg_t *t = s1;
		s1 = s2;
		s2 = t;
	}
	const double a2 = aeff * aeff;
	double t1[3], t2[3], r0[3], c[3], b2[3];
	for (int k = 0; k < 3; k++) {
		t1[k] = (s1->x2[k] - s1->x1[k]) / s1->len;
		t2[k] = (s2->x2[k] - s2->x1[k]) / s2->len;
		r0[k] = s2->x1[k] - s1->x1[k];
	}
	for (int m = 0; m < 2; m++) {
		double e[3];
		for (int k = 0; k < 3; k++) e[k] = (m ? s2->x2[k] : s2->x1[k]) - s1->x1[k];
		c[m] = dot3(e, t1);
		for (int k = 0; k < 3; k++) e[k] -= c[m] * t1[k];
		b2[m] = dot3(e, e) + a2;
	}
	// 2 直線の最近点 : n = t1 x t2、z0 = (r0 x t2)・n / |n|^2
	const double n[3] = {(t1[1] * t2[2]) - (t1[2] * t2[1]), (t1[2] * t2[0]) - (t1[0] * t2[2]),
		(t1[0] * t2[1]) - (t1[1] * t2[0])};
	const double m[3] = {(r0[1] * t2[2]) - (r0[2] * t2[1]), (r0[2] * t2[0]) - (r0[0] * t2[2]),
		(r0[0] * t2[1]) - (r0[1] * t2[0])};
	const double n2 = dot3(n, n), dn = dot3(r0, n);
	c[2] = dot3(m, n) / n2;
	b2[2] = (((dn * dn) / n2) + a2) / n2;

	return skew_eval(s1->x1, t1, s2->x1, t2, s2->len, a2, c, b2, 0, s1->len, 0);
}

// 静的な幾何二重積分 (常に正)。a1, a2 は各区間の等価半径。
double neumann_pair(const seg_t *s1, const seg_t *s2, double a1, double a2)
{
	const double aeff = 0.5 * (a1 + a2);
	double t1[3], t2[3];
	for (int c = 0; c < 3; c++) {
		t1[c] = (s1->x2[c] - s1->x1[c]) / s1->len;
		t2[c] = (s2->x2[c] - s2->x1[c]) / s2->len;
	}

	// 平行判定 : |t1 x t2|
	const double cx = (t1[1] * t2[2]) - (t1[2] * t2[1]);
	const double cy = (t1[2] * t2[0]) - (t1[0] * t2[2]);
	const double cz = (t1[0] * t2[1]) - (t1[1] * t2[0]);
	const double cross = sqrt((cx * cx) + (cy * cy) + (cz * cz));
	const double lmax = (s1->len > s2->len) ? s1->len : s2->len;

	if (cross < 1e-9) {
		// s1 の軸に射影 (a1 = 0, a2 = len1)
		const double p1 = 0;
		const double p2 = s1->len;
		double r1[3], r2[3];
		for (int c = 0; c < 3; c++) {
			r1[c] = s2->x1[c] - s1->x1[c];
			r2[c] = s2->x2[c] - s1->x1[c];
		}
		double b1 = dot3(r1, t1);
		double b2 = dot3(r2, t1);
		if (b1 > b2) {
			// 逆向きの区間 : 積分区間を昇順にして正値を返す
			const double t = b1;
			b1 = b2;
			b2 = t;
		}
		double perp[3];
		for (int c = 0; c < 3; c++) {
			perp[c] = r1[c] - (dot3(r1, t1) * t1[c]);
		}
		// 縮約カーネル : R = sqrt(軸方向^2 + perp^2 + a^2)
		const double d = sqrt(dot3(perp, perp) + (aeff * aeff));

		return fpar(p2 - b1, d) - fpar(p2 - b2, d) - fpar(p1 - b1, d) + fpar(p1 - b2, d);
	}

	// 一般 (非平行)
	double c1[3], c2[3];
	for (int c = 0; c < 3; c++) {
		c1[c] = 0.5 * (s1->x1[c] + s1->x2[c]);
		c2[c] = 0.5 * (s2->x1[c] + s2->x2[c]);
	}
	const double dx = c2[0] - c1[0];
	const double dy = c2[1] - c1[1];
	const double dz = c2[2] - c1[2];
	const double rc = sqrt((dx * dx) + (dy * dy) + (dz * dz));

	// 遠方 : 中点で 2 次まで展開 (∬ 1/R = (L1 L2/rc)[1 + Σ L_i^2 (3 (t_i・r^)^2 - 1)/(24 rc^2) - a^2/(2 rc^2)])。
	// 0 次だけだと平行の解析式と 1e-4 ずれ、平行からわずかに傾けただけで細かい分割の L が飛ぶ
	if (rc > 20 * lmax) {
		const double r2 = rc * rc, dv[3] = {dx, dy, dz};
		const double q1 = dot3(t1, dv), q2 = dot3(t2, dv);
		const double e = ((s1->len * s1->len) * (((3 * q1 * q1) / r2) - 1))
		               + ((s2->len * s2->len) * (((3 * q2 * q2) / r2) - 1)) - (12 * aeff * aeff);
		return (s1->len * s2->len / rc) * (1 + (e / (24 * r2)));
	}

	// 近接 (端点共有を含む) は内側を解析的に積分する
	return (rc > 2 * lmax) ? gauss_kernel(s1, s2, aeff, 0, 1, 0).r : skew_pair(s1, s2, aeff);
}

// 遅延補正の分割数 : 位相変化 k*L と近接度から決める
static int corr_nsub(const seg_t *s1, const seg_t *s2, double kw)
{
	const double lmax = (s1->len > s2->len) ? s1->len : s2->len;
	int nsub = 2 + (int)(kw * lmax);
	if (nsub > 8) nsub = 8;

	return nsub;
}

// 平行 (= 解析式が厳密に使える) かどうか
static int is_parallel(const seg_t *s1, const seg_t *s2)
{
	double t1[3], t2[3];
	for (int c = 0; c < 3; c++) {
		t1[c] = (s1->x2[c] - s1->x1[c]) / s1->len;
		t2[c] = (s2->x2[c] - s2->x1[c]) / s2->len;
	}
	const double cx = (t1[1] * t2[2]) - (t1[2] * t2[1]);
	const double cy = (t1[2] * t2[0]) - (t1[0] * t2[2]);
	const double cz = (t1[0] * t2[1]) - (t1[1] * t2[0]);

	return (sqrt((cx * cx) + (cy * cy) + (cz * cz)) < 1e-9);
}

// 面導体セル (リボン) が絡むか
static int is_ribbon(const seg_t *s1, const seg_t *s2)
{
	return ((s1->wid > 0) || (s2->wid > 0));
}

// セル中心間距離を寸法で割った比 (求積の粗さを決める唯一の指標)
static double ribbon_ratio(const seg_t *s1, const seg_t *s2)
{
	double c1[3], c2[3];
	for (int i = 0; i < 3; i++) {
		c1[i] = 0.5 * (s1->x1[i] + s1->x2[i]);
		c2[i] = 0.5 * (s2->x1[i] + s2->x2[i]);
	}
	const double dx = c2[0] - c1[0];
	const double dy = c2[1] - c1[1];
	const double dz = c2[2] - c1[2];
	const double rc = sqrt((dx * dx) + (dy * dy) + (dz * dz));
	double lmax = (s1->len > s2->len) ? s1->len : s2->len;
	if (s1->wid > lmax) lmax = s1->wid;
	if (s2->wid > lmax) lmax = s2->wid;

	return (lmax > 0) ? (rc / lmax) : 0;
}

// リボン用の分割数 : 近接ほど、また位相変化が大きいほど細かくする
static int ribbon_nsub(const seg_t *s1, const seg_t *s2, double kw)
{
	double lmax = (s1->len > s2->len) ? s1->len : s2->len;
	if (s1->wid > lmax) lmax = s1->wid;
	if (s2->wid > lmax) lmax = s2->wid;

	int nsub = (ribbon_ratio(s1, s2) > 2) ? 1 : 2;
	nsub += (int)(kw * lmax);
	if (nsub > 4) nsub = 4;

	return nsub;
}

/*
リボン静的部の外側求積の次数。

内側 (点から見た矩形のポテンシャル) は解析式で厳密なので、外側の被積分
関数はセルが離れるほど滑らかになり、必要な次数は距離だけで決まる。
セル寸法 h に対する中心間距離 d で測った実測相対誤差 (8 点則を基準) :

    d/h      1        2        3        5        8       10       16
  4 点  -2.7e-4  -8.4e-10 -4.9e-09 -7.7e-11 -1.8e-12 -2.9e-13 -4.3e-15
  2 点  -3.6e-3  -3.6e-05 -9.9e-05 -1.2e-05 -1.9e-06 -7.7e-07 -1.2e-07

近接 (自己項・隣接) は 8 点、中間は 4 点 (誤差 1e-9 以下)、遠方は 2 点
(同 1e-6 以下) で十分。板の分割が細かいほど遠方対の割合が増えるので、
充填コストは点数の平均で効いてくる (20x20 板で実測 4 倍前後)。
*/
static int ribbon_nq(const seg_t *s1, const seg_t *s2)
{
	const double r = ribbon_ratio(s1, s2);

	return (r <= 2.5) ? 8 : (r <= 10) ? 4 : 2;
}

/*
体積セル s2 と、細線・1 層のリボン s1 の静的部 : s2 を厚み方向にも平均する

厚みを無視して中立面のリボンにすると、線がブリックの中を通る対で M が 2 倍近くになり、Lp が正定値でなくなる
(SPICE の過渡解析が発散する)。厚み方向の関数は s1 の高さで折れるので、そこで 2 つに分けて求積する。
厚みの 10 倍より遠ければ 1 点 (誤差 (t/R)²/24)。
*/
static double thick_static(const seg_t *s1, const seg_t *s2, int nsub, int nq)
{
	static const double x4[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
	static const double w4[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
	double t[3], n[3], h = 0, r2 = 0;
	for (int i = 0; i < 3; i++) t[i] = (s2->x2[i] - s2->x1[i]) / s2->len;
	for (int i = 0; i < 3; i++) {
		const int j = (i + 1) % 3, k = (i + 2) % 3;
		const double d = 0.5 * ((s1->x1[i] + s1->x2[i]) - (s2->x1[i] + s2->x2[i]));
		n[i] = (t[j] * s2->wv[k]) - (t[k] * s2->wv[j]);
		h += d * n[i];
		r2 += d * d;
	}
	const double th = s2->thick;
	if (!(th > 0) || (r2 > 100 * th * th)) return ribbon_static(s1, s2, nsub, nq);
	h = fmax(-0.5 * th, fmin(0.5 * th, h));
	double sum = 0;
	for (int ps = 0; ps < 2; ps++) {
		const double a = ps ? h : (-0.5 * th), b = ps ? (0.5 * th) : h;
		if (!(b - a > 1e-12 * th)) continue;
		for (int q = 0; q < 4; q++) {
			const double z = (0.5 * (a + b)) + (0.5 * (b - a) * x4[q]);
			seg_t s = *s2;
			for (int i = 0; i < 3; i++) {
				s.x1[i] += z * n[i];
				s.x2[i] += z * n[i];
			}
			sum += 0.5 * (b - a) * w4[q] * ribbon_static(s1, &s, nsub, nq);
		}
	}
	return sum / th;
}

// 遅延を含む幾何二重積分 (kw = 0 なら静的値がそのまま返る)
//
// 放射抵抗は L 項と P 項の大きな値どうしの差として現れるため、静的部に
// 低次の近似 (遠方の展開) を使うとその差が汚染される。平行区間は解析式、
// 近接した対は準静的と同じ skew_pair (~1e-10、f -> 0 で準静的な値に一致する)、
// 離れた対 (被積分関数が滑らか) は補正部と同じ求積で評価する。
d_complex_t neumann_pair_k(const seg_t *s1, const seg_t *s2, double a1, double a2, double kw)
{
	// 多角形セル (三角形メッシュ由来) が絡む対 : 内側解析 (多角形閉形式) x
	// 外側三角形 Gauss。近接 (中心間距離 < 寸法の 2 倍) は各三角形を 4 分割、
	// 遠方は中点近似 (細線・リボンの遠方式と同じ形で規格化が揃っている)。
	if ((s1->npv > 0) || (s2->npv > 0)) {
		double c1[3], c2[3];
		for (int i = 0; i < 3; i++) {
			c1[i] = 0.5 * (s1->x1[i] + s1->x2[i]);
			c2[i] = 0.5 * (s2->x1[i] + s2->x2[i]);
		}
		const double dx = c2[0] - c1[0];
		const double dy = c2[1] - c1[1];
		const double dz = c2[2] - c1[2];
		const double rc = sqrt((dx * dx) + (dy * dy) + (dz * dz));
		double lmax = (s1->len > s2->len) ? s1->len : s2->len;
		if (s1->wid > lmax) lmax = s1->wid;
		if (s2->wid > lmax) lmax = s2->wid;

		d_complex_t is;
		if ((rc > 20 * lmax) && (s1 != s2)) {
			is = d_complex(s1->len * s2->len / rc, 0);
		}
		else {
			// 近接は各三角形を 4 分割、遠方は 7 点則 -> 3 点則に落とす
			is = d_complex(poly_static(s1, s2, (rc < 2 * lmax) ? 2 : 1,
				(rc <= POLY_R7 * lmax) ? 1 : 0), 0);
		}
		if (kw <= 0) return is;
		return d_add(is, poly_corr(s1, s2, kw));
	}

	// 体積セルどうし (軸・断面がそろった近接対) : Hoer-Love の閉形式。
	// 自己項 (s1 == s2) もこの式で厳密に求まる。遅延補正は薄板 (厚み << 波長)
	// なので中立面リボンの求積で評価する (静的部が解析的に厳密な点は
	// 平行区間の解析式と同じ扱い)。
	// 閉形式が使えない対 (遠方・非平行) は従来のリボン経路に落ちる :
	// セルの中立面がそのまま x1/x2/wv に入っているので追加の変換は不要。
	if (s1->vol && s2->vol && bar_use_hl(s1, s2)) {
		const d_complex_t is = d_complex(bar_pair(s1, s2), 0);
		if (kw <= 0) return is;
		return d_add(is, ribbon_corr(s1, s2, kw, ribbon_nsub(s1, s2, kw)));
	}

	if (is_ribbon(s1, s2)) {
		const int nsub = ribbon_nsub(s1, s2, kw);
		const int nq = ribbon_nq(s1, s2);
		const d_complex_t is = d_complex((s1->vol == s2->vol) ? ribbon_static(s1, s2, nsub, nq)
			: s2->vol ? thick_static(s1, s2, nsub, nq) : thick_static(s2, s1, nsub, nq), 0);
		if (kw <= 0) return is;
		return d_add(is, ribbon_corr(s1, s2, kw, nsub));
	}

	if (kw <= 0) return d_complex(neumann_pair(s1, s2, a1, a2), 0);

	const double aeff = 0.5 * (a1 + a2);
	const int nsub = corr_nsub(s1, s2, kw);

	const double is = (is_parallel(s1, s2) || (ribbon_ratio(s1, s2) <= 2))
		? neumann_pair(s1, s2, a1, a2)
		: gauss_kernel(s1, s2, aeff, 0, nsub, 0).r;

	return d_add(d_complex(is, 0), gauss_kernel(s1, s2, aeff, kw, nsub, 1));
}

// 遅延を含む自己二重積分
d_complex_t neumann_self_k(const seg_t *s, double a, double kw)
{
	if (s->wid > 0) return neumann_pair_k(s, s, a, a, kw);

	const d_complex_t is = d_complex(neumann_self(s->len, a), 0);
	if (kw <= 0) return is;

	return d_add(is, gauss_kernel(s, s, a, kw, corr_nsub(s, s, kw), 1));
}

// 自己部分インダクタンス (長さ l、等価半径 a)
double lp_self(double l, double a)
{
	return MU0 / (4 * PI) * neumann_self(l, a);
}

/*
鏡像セル (groundplane : 互いに直交する x / y / z = 一定の無限 PEC 面、3 枚まで)

面 k (軸 a = gpax[k]、位置 c = gpc[k]) の幾何鏡像は x_a -> 2c - x_a (他の成分は
そのまま)。リボンの横方向 wv・多角形の頂点リング pv・扇の基点 papex も同様に
写す (体積セルの厚み方向は中立面に対して対称なので追加の変換は不要。多角形の
巻き方は反転するが、poly_potential は向きに依存しない)。

面の部分集合 m (ビット k が面 k) ごとに鏡像が 1 つあり、反射を |m| 回重ねた
幾何鏡像に電流 (-1)^|m| 倍を流す (1 回の反射では「面に平行な成分反転・垂直
成分保存」: z 面なら (-Jx, -Jy, +Jz))。呼び出し側は t1・(M t2) (M t2 は鏡像の
幾何方向) に符号 (-1)^|m| を掛けた相互項を足す。鏡像電荷は (-1)^|m| q なので、
電位係数も鏡像との相互項に同じ符号を掛けて足す。面が直交していれば反射は
可換なので鏡像は有限個 (2^ngp - 1) で厳密。

平行な 2 面 (間隔 D、gppair) の鏡像は、反射の組 m を 2 D の整数倍 k だけずらした無限級数
±x + 2 k D になる (ずらしは反射 2 回なので向きも符号も変えない)。番号は m + 2^ngp × (0, 1, 2, ...) で、
後ろの数が k = 0, k1, -k1, k2, -k2, ... に対応する。k と -k の組の寄与は、導体の長さより近い鏡像では
1/k^2、遠い鏡像では 1/k^3 で滑らかに減るので、k <= GP_NNEAR は 1 つずつ足し、その先は倍々の区間
[K + 1/2, 2 (K + 1/2)], ... の積分とみなして 3 点の Gauss 求積にする (k は整数でなくてよい。重みは
gp_sign が符号に掛ける)。GP_NBLOCK 区間で k は約 3000 まで届く。
減るのは面に平行な電流と電荷だけで、垂直な電流の鏡像は全部同じ符号で発散する。遅延があるときは、鏡像は
静的なまま (kw = 0) 足し、残りの G(k) - G(0) を導波モードの和 (gpmode.c の gp_pair) で足す。垂直な電流の
発散もそこで H0(2) に置き換わる。静的な極限は無いので、垂直なセルは遅延ありのときだけ受け付ける (wire.c)。

M は等長変換かつ対合なので I(s1, M s2) = I(M s1, s2) が成り立ち、
t1・(M t2) = (M t1)・t2 とあわせて行列の対称性は保たれる。
z 面 1 枚のときは演算が以前の z 専用の実装と同一 (出力はビット一致)。
*/
#define GP_NNEAR  6             // 平行な 2 面の鏡像 : 1 つずつ足すずらしの数 (片側)
#define GP_NBLOCK 9             // その先の倍々の区間の数
#define GP_NSHIFT (GP_NNEAR + (3 * GP_NBLOCK))

// 片側 i 番目 (1 .. GP_NSHIFT) のずらし k と重み
static double gp_shift(int i, double *w)
{
	if (i <= GP_NNEAR) {
		*w = 1;
		return i;
	}
	const int b = (i - GP_NNEAR - 1) / 3, q = (i - GP_NNEAR - 1) % 3;
	const double h = 0.5 * ldexp(GP_NNEAR + 0.5, b);        // 区間 [2 h, 4 h]
	*w = h * ((q == 1) ? (8.0 / 9) : (5.0 / 9));
	return h * (3 + ((q - 1) * sqrt(0.6)));
}

/*
斜めの面 (groundplane = normal ...) : 面 n・x = d の反射 x -> x - 2 (n・x - d) n を全部掛け合わせた群を作る。

鏡像法が有限個で閉じるのは、2 面の間の角度 (導体側) が π/n のとき (2 面で 2n - 1 個)。角度が π/n でなければ、
群が有限でも (120 度など) 鏡像が導体側に入ってしまうので使えない。軸に垂直な面も同じ表に入れる。
*/
const char *gp_group(peec_t *p)
{
	double pl[6][4];
	int np = 0;
	if (p->gppair >= 0) return "an oblique plane cannot be combined with two parallel planes";
	for (int k = 0; k < p->ngp; k++, np++) {
		for (int c = 0; c < 3; c++) pl[np][c] = (c == p->gpax[k]) ? 1 : 0;
		pl[np][3] = p->gpc[k];
	}
	for (int k = 0; k < p->ngo; k++, np++) memcpy(pl[np], p->gon[k], sizeof(pl[0]));
	if (np > 3) return "at most 3 planes";
	for (int i = 0; i < np; i++) {
		for (int j = 0; j < i; j++) {
			const double cs = -((pl[i][0] * pl[j][0]) + (pl[i][1] * pl[j][1]) + (pl[i][2] * pl[j][2]));
			if (fabs(cs) > 1 - 1e-9) return "two planes are parallel";
			const double q = PI / acos(cs);
			if (fabs(q - floor(q + 0.5)) > 1e-6) return "the angle between two planes must be 180 / n degrees";
		}
	}
	memset(p->gpm, 0, sizeof(p->gpm));
	p->gpm[0][0] = p->gpm[0][4] = p->gpm[0][8] = p->gpm[0][12] = 1;
	int ng = 1;
	for (int g = 0; g < ng; g++) {
		for (int k = 0; k < np; k++) {
			// 面 k の反射 x 変換 g
			double t[13];
			const double *a = p->gpm[g], *n = pl[k];
			for (int c = 0; c < 4; c++) {
				double v[3];
				for (int r = 0; r < 3; r++) v[r] = (c < 3) ? a[(3 * r) + c] : a[9 + r];
				const double h = (n[0] * v[0]) + (n[1] * v[1]) + (n[2] * v[2]) - ((c == 3) ? n[3] : 0);
				for (int r = 0; r < 3; r++) *((c < 3) ? &t[(3 * r) + c] : &t[9 + r]) = v[r] - (2 * h * n[r]);
			}
			t[12] = -a[12];
			int same = 0;
			for (int q = 0; (q < ng) && !same; q++) {
				double d = 0, e = 0;
				for (int c = 0; c < 9; c++) d = fmax(d, fabs(t[c] - p->gpm[q][c]));
				for (int c = 9; c < 12; c++) e = fmax(e, fabs(t[c] - p->gpm[q][c]) - (1e-6 * (fabs(t[c]) + fabs(p->nodetol))));
				if (d > 1e-5) continue;
				if (e > 0) return "the planes do not meet in one point or line (infinitely many images)";
				same = 1;
			}
			if (same) continue;
			if (ng >= GP_MAXGRP) return "too many images (the angle between the planes is too small)";
			memcpy(p->gpm[ng++], t, sizeof(t));
		}
	}
	p->ngimg = ng - 1;
	memcpy(p->gon, pl, (size_t)np * sizeof(pl[0]));       // 以後は全部の面を gon で持つ
	p->ngo = np;
	p->ngp = 0;
	return NULL;
}

int gp_nimg(const peec_t *p)
{
	if (p->ngimg > 0) return p->ngimg;
	return p->gp ? (((1 << p->ngp) * ((p->gppair >= 0) ? ((2 * GP_NSHIFT) + 1) : 1)) - 1) : 0;
}

// 求積が Σ_{i<=N} 1/i = ln N + γ として届く高さ Z = 2 D N (gpmode.c の n = 0 の項に使う)
double gp_zcut(const peec_t *p)
{
	double s = 0;
	for (int i = 1; i <= GP_NSHIFT; i++) {
		double w;
		const double k = gp_shift(i, &w);
		s += w / k;
	}
	return 2 * p->gpd * exp(s - 0.57721566490153286);
}

double gp_sign(const peec_t *p, int m)
{
	if (p->ngimg > 0) return p->gpm[m][12];
	int c = 0;
	double w = 1;
	if ((m >> p->ngp) > 0) gp_shift(((m >> p->ngp) + 1) / 2, &w);
	m &= (1 << p->ngp) - 1;
	while (m) {
		c += m & 1;
		m >>= 1;
	}
	return (c & 1) ? -w : w;
}

void gp_pt(const peec_t *p, int m, double *x)
{
	if (p->ngimg > 0) {
		gp_vec(p, m, x);
		for (int c = 0; c < 3; c++) x[c] += p->gpm[m][9 + c];
		return;
	}
	for (int k = 0; k < p->ngp; k++) {
		if ((m >> k) & 1) {
			const int a = p->gpax[k];
			x[a] = (2 * p->gpc[k]) - x[a];
		}
	}
	const int q = m >> p->ngp;
	if (q > 0) {
		double w;
		x[p->gpax[p->gppair]] += 2 * p->gpd * gp_shift((q + 1) / 2, &w) * ((q & 1) ? 1 : -1);
	}
}

void gp_vec(const peec_t *p, int m, double *v)
{
	if (p->ngimg > 0) {
		const double *a = p->gpm[m], u[3] = {v[0], v[1], v[2]};
		for (int c = 0; c < 3; c++) v[c] = (a[3 * c] * u[0]) + (a[(3 * c) + 1] * u[1]) + (a[(3 * c) + 2] * u[2]);
		return;
	}
	for (int k = 0; k < p->ngp; k++) {
		if ((m >> k) & 1) {
			v[p->gpax[k]] = -v[p->gpax[k]];
		}
	}
}

int gp_hasax(const peec_t *p, int ax)
{
	for (int k = 0; k < p->ngp; k++) {
		if (p->gpax[k] == ax) return 1;
	}
	return 0;
}

void seg_image(const peec_t *p, const seg_t *s, int m, seg_t *out)
{
	*out = *s;
	gp_pt(p, m, out->x1);
	gp_pt(p, m, out->x2);
	gp_vec(p, m, out->wv);
	gp_pt(p, m, out->papex);
	for (int k = 0; k < s->npv; k++) {
		gp_pt(p, m, &out->pv[3 * k]);
	}
}

/*
部分インダクタンス行列の 1 要素 Lp[i][j] (kw = 2 pi f/c、0 で準静的)。

lp_fill() のループ本体をそのまま切り出したもので、両者は同じ値を返す
(圧縮経路 (hmatrix.c の ACA) と密経路がビット単位で一致する根拠)。
地板 (groundplane) の鏡像減算もここに含まれる。
*/
d_complex_t lp_entry(const peec_t *p, int i, int j, double kw)
{
	const double coef = MU0 / (4 * PI);

	// lp_fill() は上三角だけを評価して下三角へ写す。求積の次数は引数の順序に
	// 依存する (外側求積は第 1 引数のセル : 不変条件 (13)) ので、ここでも
	// i <= j に正規化しないと下三角だけ ~1e-5 ずれる。
	// I(s1, M s2) = I(M s1, s2) かつ I は対称なので鏡像項も入れ替えてよい。
	if (i > j) {
		const int t = i;
		i = j;
		j = t;
	}
	const seg_t *si = &p->seg[i];
	const seg_t *sj = &p->seg[j];

	double t1[3];
	for (int c = 0; c < 3; c++) {
		t1[c] = (si->x2[c] - si->x1[c]) / si->len;
	}

	const int nimg = gp_nimg(p);
	const int mode = (p->gppair >= 0) && (kw > 0);
	const double kwi = mode ? 0 : kw;               // 鏡像の項の波数
	if (i == j) {
		d_complex_t v = neumann_self_k(si, si->aL, kw);
		for (int m = 1; m <= nimg; m++) {
			// 自己項も自分の鏡像との相互項を足す (符号 (-1)^|m|)
			seg_t mi;
			seg_image(p, si, m, &mi);
			double tm[3] = {t1[0], t1[1], t1[2]};
			gp_vec(p, m, tm);
			const double tdm = gp_sign(p, m) * dot3(t1, tm);
			v = d_add(v, d_rmul(tdm, neumann_pair_k(si, &mi, si->aL, si->aL, kwi)));
		}
		if (mode) v = d_add(v, gp_pair(p, si, si, t1, t1, kw));
		return d_rmul(coef, v);
	}

	double t2[3];
	for (int c = 0; c < 3; c++) {
		t2[c] = (sj->x2[c] - sj->x1[c]) / sj->len;
	}
	const double tdot = dot3(t1, t2);

	// 直交するセルの寄与は恒等的に 0 (格子状の面導体では約半数を占める)。
	// 二重積分を丸ごと省く。地板があるときは鏡像側の係数 tdm も見る
	// (z 面なら tdm = tdot - 2 t1z t2z なので tdot = 0 でも 0 とは限らない)。
	d_complex_t v = d_complex(0, 0);
	if (tdot != 0) {
		v = d_rmul(tdot, neumann_pair_k(si, sj, si->aL, sj->aL, kw));
	}
	for (int m = 1; m <= nimg; m++) {
		double tm[3] = {t2[0], t2[1], t2[2]};
		gp_vec(p, m, tm);
		const double tdm = dot3(t1, tm);
		if (tdm == 0) continue;
		seg_t mj;
		seg_image(p, sj, m, &mj);
		v = d_add(v, d_rmul(gp_sign(p, m) * tdm, neumann_pair_k(si, &mj, si->aL, sj->aL, kwi)));
	}
	if (mode) v = d_add(v, gp_pair(p, si, sj, t1, t2, kw));

	return d_rmul(coef, v);
}

// 部分インダクタンス行列 (対称密行列)
// retardation = 0 なら周波数非依存なので 1 回だけ、1 なら周波数ごとに呼ぶ
void lp_fill(peec_t *p, double f, FILE *fp_log)
{
	const int n = p->nseg;
	if (n <= 0) return;

	if (p->lp == NULL) {
		p->lp = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t));
	}
	const double kw = p->retardation ? (2 * PI * f / C0) : 0;

	// 要素の評価は lp_entry() 1 箇所にまとめてある。密経路と圧縮経路
	// (hmatrix.c の ACA) が同じ関数を呼ぶので、両者は構造的にビット単位で
	// 一致する (以前は本体を二重に持っていて下三角に ~1e-5 の差が出ていた)。
	// MSVC の OpenMP 2.0 は for 文内でのインデックス宣言を許さない (C3015) ため
	// ループ変数は事前に宣言する
	int i;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
	for (i = 0; i < n; i++) {
		for (int j = i; j < n; j++) {
			p->lp[(size_t)i * n + j] = lp_entry(p, i, j, kw);
		}
	}
	// 下三角へミラー
	for (i = 0; i < n; i++) {
		for (int j = 0; j < i; j++) {
			p->lp[(size_t)i * n + j] = p->lp[(size_t)j * n + i];
		}
	}

	// 非物理的結合の検出 (|k| > 1 : 導体の重なり等) は静的な初回のみ報告する
	if (p->lpwarn) return;
	p->lpwarn = 1;
	int nwarn = 0;
	for (i = 0; i < n; i++) {
		for (int j = i + 1; j < n; j++) {
			const double m = fabs(p->lp[(size_t)i * n + j].r);
			const double s = sqrt(fabs(p->lp[(size_t)i * n + i].r * p->lp[(size_t)j * n + j].r));
			if ((m > s) && (nwarn < 10)) {
				fprintf(fp_log, "*** warning : |k| > 1 between segment %d and %d (overlapping conductors?)\n", i, j);
				nwarn++;
			}
		}
	}
}
