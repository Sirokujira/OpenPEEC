/*
skin.c

円形断面導体の内部インピーダンス (表皮効果 + 内部インダクタンス)

  Z_int(単位長) = k / (2 pi a sigma) * I0(ka) / I1(ka),   k = (1 + j) / delta
  delta = sqrt(2 / (omega mu0 sigma))                      … 表皮深さ

極限値 (検証に使用) :
  低周波 : Z -> R_dc (1 + q^4/48) + j omega mu0/(8 pi)      (q = a/delta << 1)
  高周波 : R = X -> 1 / (2 pi a delta sigma)                (q >> 1)

I0/I1 は |ka| < 15 で級数、それ以上で漸近展開
  I0(z)/I1(z) = 1 + 1/(2z) + 3/(8z^2) + 3/(8z^3) + O(z^-4)
を用いる (切り替え点での相対誤差は 1e-5 程度)。
*/

#include "peec.h"

#define ZSERIES_MAX 15.0
#define NTERM 60

static d_complex_t i0_over_i1(d_complex_t z)
{
	if (d_abs(z) < ZSERIES_MAX) {
		// 級数 : I0 = sum (z^2/4)^k / (k!)^2, I1 = (z/2) sum (z^2/4)^k / (k! (k+1)!)
		const d_complex_t z2 = d_mul(z, z);

		d_complex_t i0 = d_complex(1, 0);
		d_complex_t t = d_complex(1, 0);
		for (int k = 1; k <= NTERM; k++) {
			t = d_rmul(1.0 / (4.0 * k * k), d_mul(t, z2));
			i0 = d_add(i0, t);
			if (d_abs(t) < 1e-17 * d_abs(i0)) break;
		}

		d_complex_t s = d_complex(1, 0);
		t = d_complex(1, 0);
		for (int k = 1; k <= NTERM; k++) {
			t = d_rmul(1.0 / (4.0 * k * (k + 1)), d_mul(t, z2));
			s = d_add(s, t);
			if (d_abs(t) < 1e-17 * d_abs(s)) break;
		}
		const d_complex_t i1 = d_mul(d_rmul(0.5, z), s);

		return d_div(i0, i1);
	}

	// 漸近展開
	const d_complex_t u = d_inv(z);
	const d_complex_t u2 = d_mul(u, u);
	const d_complex_t u3 = d_mul(u2, u);

	return d_add(d_add(d_complex(1, 0), d_rmul(0.5, u)),
	             d_add(d_rmul(0.375, u2), d_rmul(0.375, u3)));
}

// 長さ len、半径 a、導電率 sigma の丸線 1 本分の内部インピーダンス
d_complex_t zint_round(double len, double a, double sigma, double freq)
{
	if ((sigma <= 0) || (len <= 0) || (a <= 0)) return d_complex(0, 0);

	const double rdc = len / (sigma * PI * a * a);
	const double omega = 2 * PI * freq;
	if (omega <= 0) return d_complex(rdc, 0);

	const double delta = sqrt(2 / (omega * MU0 * sigma));
	const double q = a / delta;

	// ka = (1 + j) a / delta
	const d_complex_t ratio = i0_over_i1(d_complex(q, q));

	// k / (2 pi a sigma) = (1 + j) / (2 pi a delta sigma)
	const double kf = 1 / (2 * PI * a * delta * sigma);

	return d_rmul(len, d_mul(d_complex(kf, kf), ratio));
}

/*
同軸線路の導体の内部インピーダンス (単位長さあたり、tline ... coax)

  芯線 (半径 a)                : Z = k / (2 pi a sigma) * I0(ka) / I1(ka)
  シールド (内 / 外半径 b / c)  : Z = k / (2 pi b sigma)
       * [I0(kb) K1(kc) + K0(kb) I1(kc)] / [I1(kc) K1(kb) - I1(kb) K1(kc)]
  k = (1 + j) / delta。シールドは外側 (r = c) で H = 0 (全電流が内側を行き帰りする)
  の解 (Schelkunoff) で、低周波で 1/(sigma pi (c^2 - b^2)) になる。

Bessel 関数は指数を外した e^{-z} I_n(z)、e^{z} K_n(z) を積分表示の台形則で求める
(被積分関数が周期的 / 二重指数的に減衰するので指数収束し、|z| の大小を問わない)。
|z| < 2 の I_n だけは桁落ちを避けて級数を使う。
*/
static d_complex_t cexp_neg(d_complex_t z)
{
	const double e = exp(-z.r);
	return d_complex(e * cos(z.i), -e * sin(z.i));
}

// e^{-z} I0(z)、e^{-z} I1(z) (Re z > 0)
static void bessel_i(d_complex_t z, d_complex_t *i0, d_complex_t *i1)
{
	const double az = d_abs(z);
	if (az < 2) {
		const d_complex_t q = d_rmul(0.25, d_mul(z, z)), e = cexp_neg(z);
		d_complex_t s0 = d_complex(1, 0), s1 = d_complex(1, 0);
		d_complex_t t0 = s0, t1 = s1;
		for (int k = 1; k <= 30; k++) {
			t0 = d_rmul(1.0 / ((double)k * k), d_mul(t0, q));
			t1 = d_rmul(1.0 / ((double)k * (k + 1)), d_mul(t1, q));
			s0 = d_add(s0, t0);
			s1 = d_add(s1, t1);
		}
		*i0 = d_mul(e, s0);
		*i1 = d_mul(e, d_mul(d_rmul(0.5, z), s1));
		return;
	}
	const int n = 40 + (int)(12 * sqrt(az));
	d_complex_t s0 = d_complex(0, 0), s1 = d_complex(0, 0);
	for (int k = 0; k <= n; k++) {
		const double th = PI * k / n, sh = sin(0.5 * th);
		const d_complex_t e = d_rmul((((k == 0) || (k == n)) ? 0.5 : 1.0) / n, cexp_neg(d_rmul(2 * sh * sh, z)));
		s0 = d_add(s0, e);
		s1 = d_add(s1, d_rmul(cos(th), e));
	}
	*i0 = s0;
	*i1 = s1;
}

// e^{z} K0(z)、e^{z} K1(z) (Re z > 0)
static void bessel_k(d_complex_t z, d_complex_t *k0, d_complex_t *k1)
{
	const double h = 0.1 / sqrt(1 + d_abs(z));
	const double tm = 2 * asinh(sqrt(35 / z.r));      // Re z (cosh t - 1) = 70
	const int n = (int)(tm / h) + 1;
	d_complex_t s0 = d_complex(0, 0), s1 = d_complex(0, 0);
	for (int k = 0; k <= n; k++) {
		const double t = k * h, sh = sinh(0.5 * t);
		const d_complex_t e = d_rmul((k == 0) ? (0.5 * h) : h, cexp_neg(d_rmul(2 * sh * sh, z)));
		s0 = d_add(s0, e);
		s1 = d_add(s1, d_rmul(cosh(t), e));
	}
	*k0 = s0;
	*k1 = s1;
}

d_complex_t zint_core(double a, double sigma, double freq)
{
	if (freq <= 0) return d_complex(1 / (sigma * PI * a * a), 0);
	const double q = sqrt(PI * freq * MU0 * sigma);      // 1 / delta
	const double kf = q / (2 * PI * a * sigma);
	d_complex_t i0, i1;
	bessel_i(d_complex(q * a, q * a), &i0, &i1);
	return d_mul(d_complex(kf, kf), d_div(i0, i1));
}

d_complex_t zint_tube(double b, double c, double sigma, double freq)
{
	if (freq <= 0) return d_complex(1 / (sigma * PI * ((c * c) - (b * b))), 0);
	const double q = sqrt(PI * freq * MU0 * sigma);
	const double kf = q / (2 * PI * b * sigma);
	d_complex_t i0b, i1b, i0c, i1c, k0b, k1b, k0c, k1c;
	bessel_i(d_complex(q * b, q * b), &i0b, &i1b);
	bessel_i(d_complex(q * c, q * c), &i0c, &i1c);
	bessel_k(d_complex(q * b, q * b), &k0b, &k1b);
	bessel_k(d_complex(q * c, q * c), &k0c, &k1c);
	// 分子・分母に e^{-k(c - b)} を掛け、残る指数は e^{-2k(c - b)} だけにする
	const double d = 2 * q * (c - b);
	const d_complex_t e = cexp_neg(d_complex(d, d));
	const d_complex_t num = d_add(d_mul(e, d_mul(i0b, k1c)), d_mul(k0b, i1c));
	const d_complex_t den = d_sub(d_mul(i1c, k1b), d_mul(e, d_mul(i1b, k1c)));
	return d_mul(d_complex(kf, kf), d_div(num, den));
}

/*
円柱導体の横磁界に対する反射係数 (高調波 k = 1 .. mm、g[k - 1])

外から来た局所展開 (ρ/r)^k に対して導体が返す多重極は -Γ_k (r/ρ)^k (ベクトルポテンシャル A_z)。
導体の中の解 I_k(κρ) と表面で A と dA/dρ を接続すると (κ = (1 + j)/δ、x = κ a)

  Γ_k = I_{k+1}(x) / I_{k-1}(x)          (直流で 0、高周波で 1 = 磁界が入らない)

比 I_{k+1}/I_k は後退漸化式で求める (そのままの I_k は溢れる)。
*/
static void iratio(d_complex_t x, int mm, d_complex_t *r)
{
	const d_complex_t xi = d_inv(x);
	d_complex_t t = d_complex(0, 0);
	for (int k = mm + 40 + (int)(2 * d_abs(x)); k >= 0; k--) {
		t = d_inv(d_add(d_rmul(2.0 * (k + 1), xi), t));
		if (k <= mm) r[k] = t;
	}
}

void refl_core(double a, double sigma, double freq, int mm, d_complex_t *g)
{
	const double q = sqrt(PI * freq * MU0 * sigma) * a;
	d_complex_t *r = (d_complex_t *)malloc((size_t)(mm + 1) * sizeof(d_complex_t));
	iratio(d_complex(q, q), mm, r);
	for (int k = 1; k <= mm; k++) g[k - 1] = d_mul(r[k], r[k - 1]);
	free(r);
}

/*
内半径 b、外半径 c の円筒の内側から見た反射係数。円筒の外は自由空間 (A ~ ρ^-k) なので、外面で
ρ dA/dρ = -k A。内面で接続すると、F_k = I_{k-1}(κb) K_{k-1}(κc) / (I_{k-1}(κc) K_{k-1}(κb)) として

  Γ_k = (1 - F_k) / (K_{k+1}/K_{k-1} - F_k I_{k+1}/I_{k-1})      (比は κb での値)

F_k は比の漸化式で k を上げる。
*/
void refl_tube(double b, double c, double sigma, double freq, int mm, d_complex_t *g)
{
	const double q = sqrt(PI * freq * MU0 * sigma);
	const d_complex_t xb = d_complex(q * b, q * b), xc = d_complex(q * c, q * c);
	d_complex_t *rb = (d_complex_t *)malloc((size_t)2 * (mm + 1) * sizeof(d_complex_t)), *rc = &rb[mm + 1];
	d_complex_t i0b, i1b, i0c, i1c, k0b, k1b, k0c, k1c;
	iratio(xb, mm, rb);
	iratio(xc, mm, rc);
	bessel_i(xb, &i0b, &i1b);
	bessel_i(xc, &i0c, &i1c);
	bessel_k(xb, &k0b, &k1b);
	bessel_k(xc, &k0c, &k1c);
	d_complex_t f = d_mul(cexp_neg(d_rmul(2, d_sub(xc, xb))), d_div(d_mul(i0b, k0c), d_mul(i0c, k0b)));
	d_complex_t sb = d_div(k1b, k0b), sc = d_div(k1c, k0c);          // K_k / K_{k-1}
	for (int k = 1; k <= mm; k++) {
		const d_complex_t nb = d_add(d_rmul(2.0 * k, d_inv(xb)), d_inv(sb));
		const d_complex_t nc = d_add(d_rmul(2.0 * k, d_inv(xc)), d_inv(sc));
		const d_complex_t den = d_sub(d_mul(nb, sb), d_mul(f, d_mul(rb[k], rb[k - 1])));
		g[k - 1] = d_div(d_sub(d_complex(1, 0), f), den);
		f = d_mul(f, d_mul(d_div(rb[k - 1], rc[k - 1]), d_div(sc, sb)));
		sb = nb;
		sc = nc;
	}
	free(rb);
}

/*
角線 (矩形断面) の内部インピーダンス

丸線のような閉形式が無いため、両極限が厳密になる工学的な合成式を使う :
  低周波 : R -> R_dc = len/(sigma A)、L_int -> mu0 len/(8 pi)
  高周波 : 電流は周長 P の表皮層 (深さ delta) を流れ
           R = X/omega*... -> len/(sigma delta P)  (R = X)
合成 : R = sqrt(R_dc^2 + R_hf^2)、L_int = L_dc L_hf / sqrt(L_dc^2 + L_hf^2)
       (どちらも滑らかで単調、両極限で厳密)
遷移域 (delta ~ 断面寸法) は近似なので、その領域の精度が要る用途では
丸線モデル (SHAPE_ROUND) を使うこと。
*/
d_complex_t zint_bar(double len, double area, double perim, double sigma, double freq)
{
	if ((sigma <= 0) || (len <= 0) || (area <= 0) || (perim <= 0)) return d_complex(0, 0);

	const double rdc = len / (sigma * area);
	const double omega = 2 * PI * freq;
	if (omega <= 0) return d_complex(rdc, 0);

	const double delta = sqrt(2 / (omega * MU0 * sigma));
	const double rhf = len / (sigma * delta * perim);

	const double ldc = MU0 * len / (8 * PI);
	const double lhf = rhf / omega;

	const double r = sqrt((rdc * rdc) + (rhf * rhf));
	const double l = ldc * lhf / sqrt((ldc * ldc) + (lhf * lhf));

	return d_complex(r, omega * l);
}

// 区間の内部インピーダンス (断面形状で振り分ける)
d_complex_t zint_seg(const seg_t *s, double freq)
{
	// 体積セル (plate の厚み分割) : 厚み方向の電流再配分は Lp 行列が
	// 陽に解くので、合成式を使うと二重計上になる。DC 抵抗のみ返す
	// (内部インダクタンスも体積自己項に含まれている)。
	if (s->diel) return d_complex(0, 0);   // 誘電体セルは mna.c が 1/(jw C_e) を入れる
	if (s->vol) return d_complex(s->res, 0);

	// 丸線のみ Bessel 閉形式。角線・面セル (plate)・パネルセル (quad / disk) は
	// 断面 (幅 x 厚さ) の合成式を使う。以前は SHAPE_BAR 以外がすべて丸線式に
	// 落ち、面セルは radius = 0 のため内部インピーダンスが 0 になっていた。
	//
	// パネルセルも plate と同じく断面を格子の双対幅から幾何的に取る
	// (area = wid x thick、physics-invariants (7)) ので、合成式の DC 極限は
	// s->res に厳密に一致し、不連続は生じない。適用しないでいると厚み方向の
	// 表皮効果 (delta < thick) が丸ごと落ちて R が過小になる
	// (1 GHz / 厚さ 0.1 mm の銅シートで plate 比 -24% だった)。
	// 面内の電流再配分は格子が解くので、ここで見ているのは厚み方向のみ。
	return (s->shape == SHAPE_ROUND)
		? zint_round(s->len, s->radius, s->sigma, freq)
		: zint_bar(s->len, s->area, s->perim, s->sigma, freq);
}
