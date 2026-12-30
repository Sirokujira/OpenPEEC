/*
transient.c

過渡応答 (transient) — 周波数掃引の逆フーリエ変換による時間波形

周波数領域ソルバーの結果 H(f) に励振パルスのスペクトル X(f) を掛けて
時間波形へ戻す :

  y(t) = ∫ H(f) X(f) e^{j 2 pi f t} df
       ≈ df [ H(0)X(0) + 2 Re Σ_{k=1..N} H(f_k) X(f_k) e^{j 2 pi f_k t} ]

掃引点は f_k = k df (k = 1..N) でなければならない (DC の整数倍で等間隔)。
`frequency = df  N*df  N-1` と書けばこの条件になる。対数掃引は不可。

励振はガウスパルス
  x(t) = exp(-(t - t0)^2 / (2 sigma^2))        (ピーク振幅 1)
  X(f) = sigma sqrt(2 pi) exp(-2 pi^2 sigma^2 f^2) exp(-j 2 pi f t0)
帯域端 f_max = f_N での減衰が att [dB] になるよう sigma を決める :
  2 pi^2 sigma^2 f_max^2 = att ln(10)/20
これで帯域打ち切りによるリンギング (Gibbs) を抑える。t0 = 4 sigma とすると
t < 0 側の裾は ~1e-7 で、因果性の破れは表示上問題にならない。

時間軸は df と f_max だけで決まる :
  サンプル数 M = 2N、 dt = 1/(2 f_max)、 全長 T = 1/df
応答が T 以内に減衰しない (Q の高い共振) と巻き込み (時間領域エイリアス)
が起きる。その場合は分割数を増やして df を小さくする。

DC 項 H(0) は掃引に含まれない (f > 0 が必須) ので、実数条件 Im H(0) = 0 の
もとで下 2 点から線形補外する (H(0) = 2 H(f_1) - H(f_2))。実数系の伝達
関数は DC で実数になるので、これは物理的にも正しい形。

出力 (tran.csv) は long 形式 :
  X : 励振パルスそのもの (表示の参照用。H = 1 として同じ合成式で作る)
  S : S 行列各成分の時間応答 (i = j なら TDR、i != j なら伝送)
  V : 平面波入射による誘起端子電圧の波形 [V] (planewave 指定時)
X と S を同じ合成式で作るので、周波数依存の無い系 (純抵抗) では
y(t) = S x(t) が打ち切り誤差込みで厳密に成り立つ。
*/

#include "peec.h"
#include <ctype.h>

// 掃引が f_k = k df (等間隔かつ DC の整数倍) になっているか
static int tran_check(const peec_t *p, FILE *fp_log)
{
	if (p->flog) {
		printf("%s\n", "*** transient : logarithmic sweep is not supported (use a linear sweep)");
		fprintf(fp_log, "%s\n", "*** transient : logarithmic sweep is not supported");
		return 1;
	}
	if (p->nfreq < 3) {
		printf("%s\n", "*** transient : at least 3 frequency points are required");
		fprintf(fp_log, "%s\n", "*** transient : at least 3 frequency points are required");
		return 1;
	}
	const double df = (p->f1 - p->f0) / (p->nfreq - 1);
	if (fabs(p->f0 - df) > 1e-6 * df) {
		printf("*** transient : sweep must be f_k = k df (start = spacing); f0 = %.6e, df = %.6e\n",
			p->f0, df);
		fprintf(fp_log, "*** transient : sweep must be f_k = k df (start = spacing); f0 = %.6e, df = %.6e\n",
			p->f0, df);
		return 1;
	}

	return 0;
}

/*
時間波形の合成。
  h    : [nfreq] 周波数応答 (NULL なら H = 1 : 励振パルスそのもの)
  xs   : [nfreq] 励振スペクトル、x0 = その DC 値 (実数)
  y    : [m] 出力波形
*/
static void tran_synth(const peec_t *p, const d_complex_t *h, const d_complex_t *xs,
	double x0, double df, double dt, int m, double *y)
{
	// DC : H(0) は実数条件のもとで下 2 点から線形補外
	const double h0 = (h == NULL) ? 1.0 : ((2 * h[0].r) - h[1].r);
	const double g0 = h0 * x0;

	for (int n = 0; n < m; n++) {
		const double t = n * dt;
		double sum = g0;
		for (int k = 0; k < p->nfreq; k++) {
			const d_complex_t g = (h == NULL) ? xs[k] : d_mul(h[k], xs[k]);
			const double ang = 2 * PI * freq_at(p, k) * t;
			sum += 2 * ((g.r * cos(ang)) - (g.i * sin(ang)));
		}
		y[n] = df * sum;
	}
}

int output_tran(const peec_t *p, const char *fn, FILE *fp_log)
{
	if (!p->tran) return 0;
	if (tran_check(p, fp_log)) return 1;

	const int nf = p->nfreq;
	const double df = p->f0;                  // = 掃引間隔 (tran_check で確認済み)
	const double fmax = p->f1;
	const int m = 2 * nf;                     // 時間サンプル数
	const double dt = 1 / (2 * fmax);

	// ガウスパルス : 帯域端で att [dB] 減衰
	const double sigma = sqrt(p->tranatt * log(10.0) / (20 * 2 * PI * PI)) / fmax;
	const double t0 = 4 * sigma;

	d_complex_t *xs = (d_complex_t *)malloc((size_t)nf * sizeof(d_complex_t));
	d_complex_t *hh = (d_complex_t *)malloc((size_t)nf * sizeof(d_complex_t));
	double *y = (double *)malloc((size_t)m * sizeof(double));
	if ((xs == NULL) || (hh == NULL) || (y == NULL)) {
		printf("%s\n", "*** memory allocation error (transient)");
		free(xs); free(hh); free(y);
		return 1;
	}

	// 励振スペクトル X(f) = sigma sqrt(2pi) exp(-2 pi^2 sigma^2 f^2) e^{-j 2 pi f t0}
	const double x0 = sigma * sqrt(2 * PI);
	for (int k = 0; k < nf; k++) {
		const double f = freq_at(p, k);
		const double a = x0 * exp(-2 * PI * PI * sigma * sigma * f * f);
		const double ph = -2 * PI * f * t0;
		xs[k] = d_complex(a * cos(ph), a * sin(ph));
	}

	FILE *fp = fopen(fn, "w");
	if (fp == NULL) {
		printf("*** file %s open error.\n", fn);
		free(xs); free(hh); free(y);
		return 1;
	}
	fprintf(fp, "type,i,j,time[s],value\n");

	// 励振パルス (参照用。S と同じ合成式なので打ち切り誤差も共通)
	tran_synth(p, NULL, xs, x0, df, dt, m, y);
	for (int n = 0; n < m; n++) {
		fprintf(fp, "X,0,0,%.9e,%.9e\n", n * dt, y[n]);
	}

	// S 行列各成分の時間応答
	if (p->smat != NULL) {
		for (int i = 0; i < p->nport; i++) {
		for (int j = 0; j < p->nport; j++) {
			for (int k = 0; k < nf; k++) {
				hh[k] = p->smat[ZIDX(p, k, i, j)];
			}
			tran_synth(p, hh, xs, x0, df, dt, m, y);
			for (int n = 0; n < m; n++) {
				fprintf(fp, "S,%d,%d,%.9e,%.9e\n", i + 1, j + 1, n * dt, y[n]);
			}
		}
		}
	}

	// 平面波入射による誘起端子電圧の波形 [V]
	if (p->voc != NULL) {
		for (int i = 0; i < p->nport; i++) {
			for (int k = 0; k < nf; k++) {
				hh[k] = p->voc[(size_t)i * nf + k];
			}
			tran_synth(p, hh, xs, x0, df, dt, m, y);
			for (int n = 0; n < m; n++) {
				fprintf(fp, "V,%d,0,%.9e,%.9e\n", i + 1, n * dt, y[n]);
			}
		}
	}

	fprintf(fp_log, "transient : %d samples, dt = %.5e s, span = %.5e s, gaussian sigma = %.5e s (t0 = %.5e s, -%.1f dB at %.5e Hz)\n",
		m, dt, m * dt, sigma, t0, p->tranatt, fmax);
	fflush(fp_log);

	free(xs);
	free(hh);
	free(y);
	fclose(fp);

	return 0;
}

/*
有理モデルの時間応答 (vftran → vftran.csv)

vectfit の H(s) = Σ r_n/(s − a_n) + d + s e に、区分線形の励振
  x(t) = Σ_k m_k (t − t_k)_+      (傾きの変化 m_k の和。ステップ・台形波)
を加えた応答を閉形式で計算する (時間刻みの誤差も 1/Δf の巻き込みも無い) :
  y(t) = Σ_k m_k Σ_n r_n R(a_n, t − t_k) + d x(t) + e x'(t)
  R(a, t) = ∫_0^t e^{a(t−τ)} τ dτ = t² φ2(a t)、  φ2(z) = (e^z − 1 − z) / z²
共役対の寄与は 2 Re(r R(a, t))。極は規格化したまま (a/ω0) 使い、時間を ω0 t で測る。
vectfit が不安定な極を折り返しているので e^{at} は発散しない。

点の多い折れ線 (table) と繰り返し (repeat) は、区切りの数 x 標本の数にならないように、極ごとの状態 z = ∫_0^t e^{a(t-τ)} x(τ) dτ を
区切りと標本の時刻ごとに厳密に進める (x は間で 1 次式) :
  z(t + h) = e^{ah} z(t) + h [x(t) φ1(ah) + (x(t + h) − x(t)) φ2(ah)]、  φ1(z) = (e^z − 1) / z
*/

// φ2(z) = (e^z − 1 − z) / z²
static d_complex_t phi2(d_complex_t z)
{
	if (d_abs(z) < 0.5) {
		// 桁落ちを避けて級数 Σ z^k / (k + 2)!
		d_complex_t s = d_complex(0, 0), t = d_complex(0.5, 0);
		for (int k = 0; k < 20; k++) {
			s = d_add(s, t);
			t = d_rmul(1.0 / (k + 3), d_mul(t, z));
		}
		return s;
	}
	const double m = exp(z.r);
	const d_complex_t u = d_complex((m * cos(z.i)) - 1 - z.r, (m * sin(z.i)) - z.i);
	return d_div(u, d_mul(z, z));
}

// φ1(z) = (e^z − 1) / z
static d_complex_t phi1(d_complex_t z)
{
	if (d_abs(z) < 0.5) return d_add(d_complex(1, 0), d_mul(z, phi2(z)));
	const double m = exp(z.r);
	return d_div(d_complex((m * cos(z.i)) - 1, m * sin(z.i)), z);
}

/*
励振の波形 : 1 行に 時刻 値 (区切りは空白・タブ・コンマ・セミコロン)。注釈と見出しの扱いは透磁率の表 (mu_table_read) と同じ。
時刻は 0 以上で増加、最初の値は 0 (その前は 0、最後の点の後はその値を保つ)。0 = 正常、1 = 誤り (msg に理由)
*/
int wave_table_read(peec_t *p, const char *fn, double unit, char *msg, size_t nmsg)
{
	char line[1024];
	int cap = 0, no = 0, bad = 0;
	FILE *fp = fopen(fn, "r");
	if (fp == NULL) {
		snprintf(msg, nmsg, "cannot open %s", fn);
		return 1;
	}
	while (!bad && (fgets(line, sizeof(line), fp) != NULL)) {
		char *tok[3];
		double v[2];
		const char *why = NULL;
		no++;
		if ((strchr(line, '\n') == NULL) && !feof(fp)) why = "the line is too long";
		char *s = ((no == 1) && !strncmp(line, "\xEF\xBB\xBF", 3)) ? &line[3] : line;     // UTF-8 の BOM
		s[strcspn(s, "#!%")] = '\0';
		const int nt = tokenize(s, " \t,;\r\n", tok, 3);
		if ((why == NULL) && (nt == 0)) continue;
		if ((why == NULL) && (p->vfnwav == 0)) {
			const unsigned char h = (unsigned char)((tok[0][0] == '"') ? tok[0][1] : tok[0][0]);
			if (isalpha(h) || (h >= 0x80)) continue;
		}
		if ((why == NULL) && (nt != 2)) why = "two columns (time, value) are required";
		for (int k = 0; (why == NULL) && (k < 2); k++) {
			if (!str_real(tok[k], &v[k])) why = "not a finite number";
		}
		if (why == NULL) {
			v[0] *= unit;
			if ((v[0] < 0) || ((p->vfnwav > 0) && (v[0] <= p->vfwav[2 * (p->vfnwav - 1)]))) why = "times must not be negative and must increase";
			else if ((p->vfnwav == 0) && (v[1] != 0)) why = "the first value must be 0 (a jump has no finite rise time)";
		}
		if ((why == NULL) && (p->vfnwav == cap)) {
			cap = (cap > 0) ? (2 * cap) : 64;
			double *q = (double *)realloc(p->vfwav, (size_t)2 * cap * sizeof(double));
			if (q == NULL) why = "memory allocation error";
			else p->vfwav = q;
		}
		if (why != NULL) {
			snprintf(msg, nmsg, "%s, line %d : %s", fn, no, why);
			bad = 1;
			break;
		}
		memcpy(&p->vfwav[2 * p->vfnwav], v, sizeof(v));
		p->vfnwav++;
	}
	fclose(fp);
	if (!bad && (p->vfnwav < 2)) {
		snprintf(msg, nmsg, "%s : at least 2 points are required", fn);
		bad = 1;
	}
	return bad;
}

// 折れ線の励振の状態
typedef struct {
	double t, x, m;               // 時刻、値、傾き (右側)
	int    i;                     // 次に通る点
	double k;                     // 何周期目か
	d_complex_t *z;               // [np] 極ごとの状態 (時間は ω0 t で測る)
} wstate_t;

static void wave_step(const peec_t *p, const d_complex_t *pole, const int *kind, double w0, double h, wstate_t *s)
{
	const double x1 = s->x + (s->m * h), w = w0 * h;
	if (!(h > 0)) return;
	for (int q = 0; q < p->vfnp; q++) {
		if (kind[q] == 2) continue;
		const d_complex_t a = d_rmul(w, pole[q]);
		const double e = exp(a.r);
		const d_complex_t r = d_add(d_rmul(s->x, phi1(a)), d_rmul(x1 - s->x, phi2(a)));
		s->z[q] = d_add(d_mul(d_complex(e * cos(a.i), e * sin(a.i)), s->z[q]), d_rmul(w, r));
	}
	s->x = x1;
}

// 時刻 t まで進める。t と丸めの範囲で重なる点は通ったことにする (傾きは右側の値)
static void wave_advance(const peec_t *p, const d_complex_t *pole, const int *kind, double w0, double t, wstate_t *s)
{
	const int n = p->vfnwav;
	const double *w = p->vfwav;
	while (s->i < n) {
		const double tb = (s->k * p->vfrep) + w[2 * s->i];
		if (tb > t + (1e-13 * p->vftstop)) break;
		wave_step(p, pole, kind, w0, tb - s->t, s);
		s->t = fmax(s->t, tb);
		s->x = w[(2 * s->i) + 1];
		s->m = (s->i + 1 < n) ? ((w[(2 * s->i) + 3] - w[(2 * s->i) + 1]) / (w[(2 * s->i) + 2] - w[2 * s->i])) : 0;
		s->i++;
		if ((s->i == n) && (p->vfrep > 0)) {
			s->i = 0;
			s->k++;
		}
	}
	wave_step(p, pole, kind, w0, t - s->t, s);
	s->t = fmax(s->t, t);
}

// x : [nport*ncol × nl] (ncol = nport、平面波の誘起電圧 V は 1) 要素ごとの係数 (極の係数、d、(Y / Z だけ) e)。vfit.c の配置
int output_vftran(const peec_t *p, const char *fn, int ncol, const d_complex_t *pole, const int *kind,
	const double *x, int nl, double w0, FILE *fp_log)
{
	const int np = p->vfnp, nt = p->vftran, nm = p->nport * ncol;
	double tk[4], mk[4];
	int nb = 0;
	if (p->vfnwav == 0) {
		// 台形波の区切り
		tk[nb] = 0;
		mk[nb++] = 1 / p->vftr;
		tk[nb] = p->vftr;
		mk[nb++] = -1 / p->vftr;
	}
	if ((p->vfnwav == 0) && (p->vftw >= 0)) {
		tk[nb] = p->vftr + p->vftw;
		mk[nb++] = -1 / p->vftf;
		tk[nb] = p->vftr + p->vftw + p->vftf;
		mk[nb++] = 1 / p->vftf;
	}

	double *g = (double *)malloc((size_t)(np + 2) * sizeof(double));
	double *y = (double *)malloc((size_t)(nt + 1) * (nm + 1) * sizeof(double));
	wstate_t ws;
	memset(&ws, 0, sizeof(ws));
	ws.z = (d_complex_t *)calloc((size_t)np, sizeof(d_complex_t));
	FILE *fp = fopen(fn, "w");
	if ((g == NULL) || (y == NULL) || (ws.z == NULL) || (fp == NULL)) {
		free(ws.z);
		printf("*** %s : memory allocation or file open error\n", fn);
		free(g);
		free(y);
		if (fp != NULL) fclose(fp);
		return 1;
	}

	for (int k = 0; k <= nt; k++) {
		const double t = p->vftstop * k / nt;
		// g : 基底ごとの応答 (vf_basis と同じ並び)、g[np] = x(t)、g[np + 1] = x'(t)/ω0
		for (int q = 0; q < np + 2; q++) g[q] = 0;
		if (p->vfnwav > 0) {
			wave_advance(p, pole, kind, w0, t, &ws);
			g[np] = ws.x;
			g[np + 1] = ws.m / w0;
			for (int q = 0; q < np; q++) {
				if (kind[q] == 0) g[q] = ws.z[q].r;
				else if (kind[q] == 1) {
					g[q] = 2 * ws.z[q].r;
					g[q + 1] = -2 * ws.z[q].i;
				}
			}
		}
		for (int b = 0; b < nb; b++) {
			const double u = t - tk[b];
			if (u < 0) continue;
			const double w = w0 * u, m = mk[b] / w0;
			g[np] += mk[b] * u;
			g[np + 1] += m;
			for (int q = 0; q < np; q++) {
				if (kind[q] == 2) continue;
				const d_complex_t r = d_rmul(m * w * w, phi2(d_rmul(w, pole[q])));
				if (kind[q] == 0) g[q] += r.r;
				else {
					// 留数 c1 + j c2 の対 : 2 Re((c1 + j c2) R)
					g[q] += 2 * r.r;
					g[q + 1] -= 2 * r.i;
				}
			}
		}
		y[k] = g[np];
		for (int m = 0; m < nm; m++) {
			double s = 0;
			for (int q = 0; q < nl; q++) s += x[((size_t)m * nl) + q] * g[q];
			y[((size_t)(m + 1) * (nt + 1)) + k] = s;
		}
	}

	fprintf(fp, "type,i,j,time[s],value\n");
	for (int m = 0; m <= nm; m++) {
		for (int k = 0; k <= nt; k++) {
			const double t = p->vftstop * k / nt, v = y[((size_t)m * (nt + 1)) + k];
			if (m == 0) fprintf(fp, "X,0,0,%.9e,%.9e\n", t, v);
			else fprintf(fp, "%c,%d,%d,%.9e,%.9e\n", p->vfpar, ((m - 1) / ncol) + 1, (p->vfpar == 'V') ? 0 : (((m - 1) % ncol) + 1), t, v);
		}
	}
	fclose(fp);
	free(g);
	free(y);
	free(ws.z);

	double tmin = ((p->vftw >= 0) && (p->vftf < p->vftr)) ? p->vftf : p->vftr;
	if (p->vfnwav > 0) {
		// 折れ線の立上り : 全振幅を最も急な傾きで割った時間
		double lo = 0, hi = 0, sl = 0;
		for (int k = 0; k < p->vfnwav; k++) {
			const double *w = &p->vfwav[2 * k];
			lo = fmin(lo, w[1]);
			hi = fmax(hi, w[1]);
			if (k > 0) sl = fmax(sl, fabs((w[1] - w[-1]) / (w[0] - w[-2])));
		}
		tmin = (sl > 0) ? ((hi - lo) / sl) : p->vftstop;
		fprintf(fp_log, "vftran waveform : %d points, %.5e to %.5e s, range %.5e to %.5e", p->vfnwav, p->vfwav[0], p->vfwav[2 * (p->vfnwav - 1)], lo, hi);
		if (p->vfrep > 0) fprintf(fp_log, ", repeated every %.5e s", p->vfrep);
		fprintf(fp_log, "\n");
	}
	const double fk = 0.35 / tmin;        // 立上り時間に対応する帯域の目安
	fprintf(fp_log, "vftran : %s, %d intervals, span = %.5e s, rise = %.5e s (bandwidth 0.35/tr = %.5e Hz, sweep up to %.5e Hz)\n",
		fn, nt, p->vftstop, (p->vfnwav > 0) ? tmin : p->vftr, fk, freq_at(p, p->nfreq - 1));
	if (fk > freq_at(p, p->nfreq - 1)) {
		printf("*** warning : vftran : the edge (0.35/tr = %.3e Hz) exceeds the swept band, the rational model is extrapolated\n", fk);
	}
	return 0;
}
