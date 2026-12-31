/*
igse.c

正弦波でない電流での芯の損失 (iGSE、improved generalized Steinmetz equation。
corewave = ポート番号 t1 i1 t2 i2 ... → core.csv の Bpp / igse)

  P = (1/T) ∫ ki |dB/dt|^α (ΔB)^(β-α) dt
  ki = k / ((2π)^(α-1) 2^(β-α) ∫_0^2π |cosθ|^α dθ)

k, α, β は正弦波の Steinmetz の式 (steinmetz) と同じ係数で、正弦波なら同じ値に戻る。

- 電流は 1 周期の折れ線 (t は周期に対する割合) なので、B(t) も折れ線で、積分は閉形式。
- ΔB は 1 周期の 2 時刻の B の差 (ベクトル) の最大。直流分は効かない。
- 途中の折り返し (マイナーループ) は、そのループの振れ幅を ΔB として分けて数える。ループは、ΔB を与える 2 時刻を
  結ぶ方向への射影 u(t) で分ける (向きの変わらない磁界なら B(t) そのもの)。|dB/dt| はベクトルの大きさ。
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "peec.h"

typedef struct {
	const double *u;     // [n+1] 射影 (u[0] = u[n] = 最大)
	const double *w;     // [n] 区間の ∫ |dB/dt|^α dt / T
	double e;            // β - α
} loop_t;

// [n] ポートの電流の 1 周期の折れ線の、割合 t での値
static double wave_at(const cwave_t *c, double t)
{
	int k = c->n - 1;     // t[k] <= t < t[k+1] (周期的)
	while ((k >= 0) && (c->t[k] > t)) k--;
	const int a = (k < 0) ? c->n - 1 : k, b = (a + 1) % c->n;
	const double ta = c->t[a] - ((k < 0) ? 1 : 0), tb = c->t[b] + (((b == 0) && (k >= 0)) ? 1 : 0);
	return c->i[a] + ((c->i[b] - c->i[a]) * (t - ta) / (tb - ta));
}

static int cmp_double(const void *a, const void *b)
{
	const double x = *(const double *)a, y = *(const double *)b;
	return (x > y) - (x < y);
}

// 全部の波形の折れ点を合わせた時刻 t[] (昇順) と、各ポートの電流 cur[点 * ncw + 波形]。点の数を返す。配列の大きさは ncw * CW_MAX (* ncw)
int igse_times(const peec_t *p, double *t, double *cur)
{
	int m = 0, n = 0;
	for (int j = 0; j < p->ncw; j++) {
		for (int k = 0; k < p->cw[j].n; k++) t[m++] = p->cw[j].t[k];
	}
	qsort(t, (size_t)m, sizeof(double), cmp_double);
	for (int k = 0; k < m; k++) {
		if ((n == 0) || (t[k] - t[n - 1] > 1e-12)) t[n++] = t[k];
	}
	for (int k = 0; k < n; k++) {
		for (int j = 0; j < p->ncw; j++) cur[(k * p->ncw) + j] = wave_at(&p->cw[j], t[k]);
	}
	return n;
}

double igse_ki(const stm_t *s)
{
	// ∫_0^2π |cosθ|^α dθ = 2 sqrt(π) Γ((α+1)/2) / Γ(α/2 + 1)
	const double c = 2 * sqrt(PI) * exp(lgamma(0.5 * (s->alpha + 1)) - lgamma((0.5 * s->alpha) + 1));
	return s->k / (pow(2 * PI, s->alpha - 1) * pow(2, s->beta - s->alpha) * c);
}

// 節点 i から始まり、区間 j (節点 j と j + 1 の間) で u[i] の高さに戻る閉じたループの Σ w (ΔB)^(β-α)。
// s = 1 なら始点が最大、-1 なら最小。途中の折り返しは再帰で分ける
static double loop_sum(const loop_t *q, double s, int i, int j)
{
	const double *u = q->u;
	int m = i;
	for (int k = i + 1; k <= j; k++) {
		if (s * u[k] < s * u[m]) m = k;
	}
	const double range = s * (u[i] - u[m]);
	const double r = (range > 0) ? pow(range, q->e) : 0;
	double sum = 0, c = u[i];     // c : ここまで進んだ高さ

	for (int part = 0; part < 2; part++) {
		// 前半は最大から最小 (節点 m) へ、後半は最小から u[i] へ。d の向きに進む分だけを、このループに数える
		const double d = (part == 0) ? -s : s;
		const int last = (part == 0) ? m - 1 : j;
		for (int k = (part == 0) ? i : m; k <= last; k++) {
			if (d * (u[k + 1] - c) < 0) {
				// 逆戻り : 高さ c に戻る区間までが内側のループ。戻った区間の残りを、このループで続ける
				int e = k + 1;
				while ((e < last) && (d * (u[e + 1] - c) < 0)) e++;
				sum += loop_sum(q, d, k, e);
				k = e;
			}
			const double top = ((part == 1) && (k == j)) ? u[i] : u[k + 1];
			const double du = fabs(u[k + 1] - u[k]);
			sum += q->w[k] * r * ((du > 0) ? fabs(top - c) / du : 1);
			c = top;
		}
	}
	return sum;
}

// 時刻 t[n] (割合) の磁束密度 b[3n] の折れ線の損失 [W/m^3]。f は繰り返し周波数、*bpp に ΔB。work は [2n + 1]
double igse_loss(const stm_t *s, double ki, double f, int n, const double *t, const double *b, double *work, double *bpp)
{
	int i0 = 0, i1 = 0;
	double d2 = 0;
	for (int i = 0; i < n; i++) {
		for (int j = i + 1; j < n; j++) {
			const double x = b[3 * j] - b[3 * i], y = b[(3 * j) + 1] - b[(3 * i) + 1], z = b[(3 * j) + 2] - b[(3 * i) + 2];
			const double r2 = (x * x) + (y * y) + (z * z);
			if (r2 > d2) {
				d2 = r2;
				i0 = i;
				i1 = j;
			}
		}
	}
	*bpp = sqrt(d2);
	if ((s == NULL) || (d2 <= 0)) return 0;

	// ΔB の一方の端 i0 から始める : 射影はここで最大 (どの 2 時刻の差も ΔB 以下)
	double *u = work, *w = &work[n + 1];
	for (int k = 0; k < n; k++) {
		const int a = (i0 + k) % n, c = (a + 1) % n;
		const double dt = t[c] - t[a] + ((c <= a) ? 1 : 0);
		double v = 0, db = 0;
		for (int x = 0; x < 3; x++) {
			v += (b[(3 * a) + x] - b[(3 * i1) + x]) * (b[(3 * i0) + x] - b[(3 * i1) + x]);
			db += (b[(3 * c) + x] - b[(3 * a) + x]) * (b[(3 * c) + x] - b[(3 * a) + x]);
		}
		u[k] = v / *bpp;
		w[k] = dt * pow(f * sqrt(db) / dt, s->alpha);
	}
	u[n] = u[0];
	for (int k = 1; k < n; k++) u[k] = fmin(u[k], u[0]);     // 丸めで始点を越えないように

	loop_t q;
	q.u = u;
	q.w = w;
	q.e = s->beta - s->alpha;
	return ki * loop_sum(&q, 1, 0, n - 1);
}
