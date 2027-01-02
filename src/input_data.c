/*
input_data.c

.peec 入力ファイルの読み込み (key = value 形式、OpenFDTD sol/input_data.c の方式)
キー省略時の既定値は後方互換 (従来動作と一致) になるよう初期化する。
*/

#include "peec.h"
#include <ctype.h>
#include <limits.h>

#define MAXTOKEN 100
#define MAXLINE 8192      // 1 行の上限 (BUFSIZ は MSVC で 512 しか無く、8 本の mtl_l が入らない)

// 動的配列の伸長 (C99 VLA は MSVC 非対応のため malloc/realloc + フラット配列を使う)
#define APPEND(ptr, num, cap, type) \
	do { \
		if ((num) >= (cap)) { \
			const int newcap = (cap) ? (2 * (cap)) : 16; \
			type *q = ((cap) > INT_MAX / 8) ? NULL : (type *)realloc((ptr), (size_t)newcap * sizeof(type)); \
			if (q == NULL) { \
				printf("%s\n", "*** memory allocation error (input data)"); \
				return 1; \
			} \
			(ptr) = q; \
			(cap) = newcap; \
		} \
	} while (0)

// 分割数など個数の上限 (積は wire.c / 下の検査で double で調べる)
#define MAXCOUNT 1000000

// 実数の語 : 語全体が有限の数でなければ *err = 1 (メッセージは 1 行につき最初の 1 個)
static double num(const char *key, const char *str, int *err)
{
	double v = 0;
	if (!str_real(str, &v)) {
		if (!*err) printf("*** %s : '%s' is not a finite number\n", key, str);
		*err = 1;
		return 0;
	}
	return v;
}

// lo 以上 hi 以下の整数の語 (1e3 のように値が整数なら指数形でもよい)
static int inum(const char *key, const char *str, int lo, int hi, int *err)
{
	int v = 0;
	if (!str_int(str, &v) || (v < lo) || (v > hi)) {
		if (!*err) printf("*** %s : '%s' is not an integer between %d and %d\n", key, str, lo, hi);
		*err = 1;
		return lo;
	}
	return v;
}

// 個数 (下限は各キーが調べる)
static int count(const char *key, const char *str, int *err)
{
	return inum(key, str, 0, MAXCOUNT, err);
}

// 非負整数のノード id
static int nodeid(const char *key, const char *str, int *err)
{
	return inum(key, str, 0, 100000000, err);
}

// ncid の容量 cap に合わせて座標配列を伸ばす
static int grow_xyz(peec_t *p, int cap)
{
	double *q = (double *)realloc(p->ncxyz, (size_t)cap * 3 * sizeof(double));
	if (q == NULL) {
		printf("%s\n", "*** memory allocation error (input data)");
		return 1;
	}
	p->ncxyz = q;
	return 0;
}

static void updatemax(peec_t *p, int id)
{
	if (id > p->maxid) p->maxid = id;
}

/*
らせん (helix) を直線の wire 列に展開する。

  軸    : c を通り単位ベクトル ax の向き
  中心  : c を始点 s の回転面へ射影した c' = c + ((s - c)・ax) ax
  半径  : R = |s - c'|  (始点は軸上にあってはならない)
  基底  : e1 = (s - c')/R、e2 = ax x e1  (e1 -> e2 が +ax に対して右ねじ)
  点 k  : c' + R (cos th_k e1 + sin th_k e2) + (pitch turns k/n) ax、
          th_k = 2 pi turns k/n、k = 0 .. n、n = ceil(分割数 x 巻数)

始点・終点に id が付いていれば node = と同じ束縛座標として登録する
(座標は展開に使ったものそのものなので nodetol マージが必ず成立する)。
*/
static int helix_expand(peec_t *p, helix_t *h, double a, double sigma, int ndiv,
	int *cwire, int *cnode)
{
	double na = sqrt((h->ax[0] * h->ax[0]) + (h->ax[1] * h->ax[1]) + (h->ax[2] * h->ax[2]));
	if (na <= 0) return 1;
	for (int k = 0; k < 3; k++) h->ax[k] /= na;

	double d[3], e1[3], e2[3];
	double dp = 0;
	for (int k = 0; k < 3; k++) {
		d[k] = h->s[k] - h->c[k];
		dp += d[k] * h->ax[k];
	}
	for (int k = 0; k < 3; k++) {
		h->c[k] += dp * h->ax[k];          // 始点の回転面へ射影
		e1[k] = d[k] - (dp * h->ax[k]);
	}
	h->radius = sqrt((e1[0] * e1[0]) + (e1[1] * e1[1]) + (e1[2] * e1[2]));
	if (h->radius <= 0) return 1;
	for (int k = 0; k < 3; k++) e1[k] /= h->radius;
	e2[0] = (h->ax[1] * e1[2]) - (h->ax[2] * e1[1]);
	e2[1] = (h->ax[2] * e1[0]) - (h->ax[0] * e1[2]);
	e2[2] = (h->ax[0] * e1[1]) - (h->ax[1] * e1[0]);

	const double nseg = ceil((ndiv * h->turns) - 1e-9);
	if (!(nseg <= MAXCOUNT)) return 1;
	h->nseg = (nseg < 1) ? 1 : (int)nseg;
	h->iwire = p->nwire;
	h->len = 0;

	double prev[3];
	for (int k = 0; k < 3; k++) prev[k] = h->s[k];
	for (int i = 1; i <= h->nseg; i++) {
		const double t = (double)i / h->nseg;
		const double th = 2 * PI * h->turns * t;
		const double z = h->pitch * h->turns * t;
		double pt[3];
		for (int k = 0; k < 3; k++) {
			pt[k] = h->c[k] + (h->radius * ((cos(th) * e1[k]) + (sin(th) * e2[k])))
			      + (z * h->ax[k]);
		}
		APPEND(p->wire, p->nwire, *cwire, wire_t);
		wire_t *w = &p->wire[p->nwire];
		memset(w, 0, sizeof(wire_t));
		for (int k = 0; k < 3; k++) {
			w->x1[k] = prev[k];
			w->x2[k] = pt[k];
		}
		w->shape = SHAPE_ROUND;
		w->radius = a;
		w->sigma = sigma;
		w->ndiv = 1;
		h->len += sqrt(((pt[0] - prev[0]) * (pt[0] - prev[0]))
		             + ((pt[1] - prev[1]) * (pt[1] - prev[1]))
		             + ((pt[2] - prev[2]) * (pt[2] - prev[2])));
		p->nwire++;
		for (int k = 0; k < 3; k++) prev[k] = pt[k];
	}
	for (int k = 0; k < 3; k++) h->e[k] = prev[k];

	// 端点のノード id (node = と同じ束縛座標として登録)
	for (int end = 0; end < 2; end++) {
		const int id = end ? h->nend : h->nstart;
		const double *x = end ? h->e : h->s;
		if (id < 0) continue;
		APPEND(p->ncid, p->nnodexyz, *cnode, int);
		if (grow_xyz(p, *cnode)) return 1;
		p->ncid[p->nnodexyz] = id;
		for (int k = 0; k < 3; k++) p->ncxyz[3 * p->nnodexyz + k] = x[k];
		updatemax(p, id);
		p->nnodexyz++;
	}
	return 0;
}

// 誘電体の分散 : token[it0] = eps_inf、その後ろに極の並び (書式は dielectric の説明)。
// 書式の誤りは *err = 1、メッセージを出したときは 1 を返す
static int diel_poles(char **token, int ntoken, int it0, const char *key, diel_t *e, int *err)
{
	e->epsinf = num(key, token[it0], err);
	const int nrest = ntoken - it0 - 1;   // eps_inf の後ろの語数
	if (nrest == 1) {
		// 単極 (従来の書き方) : 強度は epsr - eps_inf
		e->npole = 1;
		e->pf[0] = num(key, token[it0 + 1], err);
		e->pde[0] = e->epsr - e->epsinf;
	}
	else {
		// 多極 : Debye 極 (f_k de_k) と Lorentz 極
		// (lorentz f_k de_k g_k) の並び。語が余ったら誤り
		int it = it0 + 1;
		while (!*err && (it < ntoken)) {
			if (e->npole >= DIEL_MAXPOLE) {
				printf("*** %s : too many poles\n", key);
				return 1;
			}
			// 種類 : lorentz f0 de g / drude fp g / sigma s / (既定) Debye f de
			int kind = POLE_DEBYE;
			if (!strcmp(token[it], "lorentz")) kind = POLE_LORENTZ;
			else if (!strcmp(token[it], "drude")) kind = POLE_DRUDE;
			else if (!strcmp(token[it], "sigma")) kind = POLE_SIGMA;
			if (kind != POLE_DEBYE) it++;
			const int nw = (kind == POLE_LORENTZ) ? 3 : (kind == POLE_SIGMA) ? 1 : 2;
			if ((it + nw) > ntoken) {
				*err = 1;
				break;
			}
			const int k = e->npole;
			e->pkind[k] = kind;
			if (kind == POLE_SIGMA) {
				e->pde[k] = num(key, token[it], err);
			}
			else if (kind == POLE_DRUDE) {
				e->pf[k] = num(key, token[it], err);
				e->pg[k] = num(key, token[it + 1], err);
			}
			else {
				e->pf[k] = num(key, token[it], err);
				e->pde[k] = num(key, token[it + 1], err);
				if (kind == POLE_LORENTZ) e->pg[k] = num(key, token[it + 2], err);
			}
			e->npole++;
			it += nw;
		}
	}

	// eps_inf は 1 以上 epsr 以下 (強度 de_k > 0 の和だけ下がる)。
	// 定数 tand と分散の併用は損失の二重計上なので拒否する
	if ((e->epsinf < 1) || (e->epsinf > e->epsr) || (e->tand != 0)) *err = 1;
	// 各項の正値性。Drude / 導電率は直流で発散するので直流極限の和に入れない
	double sde = 0;
	for (int k = 0; k < e->npole; k++) {
		const int kind = e->pkind[k];
		if (kind == POLE_SIGMA) {
			if (e->pde[k] <= 0) *err = 1;
			continue;
		}
		if (e->pf[k] <= 0) *err = 1;
		if (((kind == POLE_LORENTZ) || (kind == POLE_DRUDE)) && (e->pg[k] <= 0)) *err = 1;
		if (kind == POLE_DRUDE) continue;
		if (e->pde[k] <= 0) *err = 1;
		sde += e->pde[k];
	}
	// 直流極限の整合 : eps_inf + sum de_k = epsr
	// (単極では定義上厳密に成り立つ。多極は書き間違いの番人)
	if (!*err && (fabs(sde - (e->epsr - e->epsinf)) > 1e-9 * e->epsr)) {
		printf("*** %s : sum of pole strengths must equal epsr - eps_inf\n", key);
		return 1;
	}
	return 0;
}

// 結合したインダクタの結合係数の行列 K (対角 1) が半正定値か (負のインダクタンスを
// 作らないか) を K + eps I の Cholesky 分解で調べる。|k| = 1 (最小固有値 0) は通す。
// 桁を丸めて書いた k も通すため eps は 1e-6。半正定値でなければ (メモリ不足も) 1
static int mutual_indefinite(const peec_t *p)
{
	const char errmem[] = "*** memory allocation error (mutual)";
	int *idx = (int *)malloc((size_t)(p->nind + 1) * sizeof(int));
	if (idx == NULL) {
		printf("%s\n", errmem);
		return 1;
	}
	for (int j = 0; j < p->nind; j++) idx[j] = -1;
	int n = 0;
	for (int i = 0; i < p->nmut; i++) {
		if (idx[p->mut[i].l1] < 0) idx[p->mut[i].l1] = n++;
		if (idx[p->mut[i].l2] < 0) idx[p->mut[i].l2] = n++;
	}
	double *a = (double *)calloc((size_t)n * n + 1, sizeof(double));
	if (a == NULL) {
		printf("%s\n", errmem);
		free(idx);
		return 1;
	}
	for (int j = 0; j < n; j++) a[((size_t)j * n) + j] = 1 + 1e-6;
	int bad = 0;
	for (int i = 0; i < p->nmut; i++) {
		const int q = idx[p->mut[i].l1], r = idx[p->mut[i].l2];
		a[((size_t)q * n) + r] = a[((size_t)r * n) + q] = p->mut[i].k;
	}
	for (int j = 0; !bad && (j < n); j++) {
		double *aj = &a[(size_t)j * n];
		for (int i = 0; i <= j; i++) {
			const double *ai = &a[(size_t)i * n];
			double t = aj[i];
			for (int k = 0; k < i; k++) t -= ai[k] * aj[k];
			if (i < j) aj[i] = t / ai[i];
			else if (!(t > 0)) bad = 1;
			else aj[i] = sqrt(t);
		}
	}
	free(a);
	free(idx);
	if (bad) printf("%s\n", "*** mutual : the coupling matrix is not positive semidefinite (negative inductance)");
	return bad;
}

static int cmp_pair(const void *a, const void *b)
{
	const int *u = (const int *)a, *v = (const int *)b;
	if (u[0] != v[0]) return (u[0] < v[0]) ? -1 : 1;
	return (u[1] < v[1]) ? -1 : (u[1] > v[1]);
}

// 同じ対への mutual が 2 行あれば (メモリ不足も) 1
static int mutual_repeated(const peec_t *p)
{
	int *q = (int *)malloc((size_t)2 * p->nmut * sizeof(int));
	if (q == NULL) {
		printf("%s\n", "*** memory allocation error (mutual)");
		return 1;
	}
	for (int i = 0; i < p->nmut; i++) {
		const int a = p->mut[i].l1, b = p->mut[i].l2;
		q[2 * (size_t)i] = (a < b) ? a : b;
		q[(2 * (size_t)i) + 1] = (a < b) ? b : a;
	}
	qsort(q, (size_t)p->nmut, 2 * sizeof(int), cmp_pair);
	int dup = 0;
	for (size_t i = 1; !dup && (i < (size_t)p->nmut); i++) {
		if (!cmp_pair(&q[2 * i], &q[2 * (i - 1)])) {
			dup = 1;
			printf("*** mutual : more than one line for the pair %s %s\n", p->ind[q[2 * i]].name, p->ind[q[(2 * i) + 1]].name);
		}
	}
	free(q);
	return dup;
}

int input_data(FILE *fp, FILE *fp_log, peec_t *p)
{
	int    nline = 0;
	char   strline[MAXLINE], strkey[MAXLINE], strsave[MAXLINE];
	char   *token[MAXTOKEN + 1];
	int    inprism = 0;              // 1 = 最後の磁性体が mprism (mpath の行を受け取る)
	char   eqstr[] = "=", nostr[] = "";
	const char sep[] = " \t";
	const char errfmt2[] = "*** invalid %s data\n";
	int    cres = 0, ccap = 0, cind = 0, cmut = 0, csrc = 0, cport = 0, cwire = 0, cnode = 0;
	int    ctl = 0, cexcit = 0, csb = 0, cml = 0;
	int    cplate = 0, cpanel = 0, cdiel = 0, cdb = 0, cmb = 0, cnf = 0, chelix = 0, cstm = 0, ccw = 0, cdc = 0, csat = 0, cdcl = 0;

	// initialize (既定値 : キー省略時は従来動作)
	memset(p, 0, sizeof(peec_t));
	p->nodetol = 1e-8;
	p->gppair = -1;
	p->gmin = 0;
	p->refnode = -1;
	p->tranatt = 40;              // 過渡応答 : 帯域端でのガウス励振の減衰 [dB]
	p->ctol = 1e-6;               // 圧縮 (compression) の ACA 相対許容誤差

	// read
	while (fgets(strline, sizeof(strline), fp) != NULL) {
		// バッファより長い行 : 残りを次の行と読み違えない (注釈と title は切り捨て、データは誤り)
		int toolong = 0;
		if ((strlen(strline) == sizeof(strline) - 1) && (strline[sizeof(strline) - 2] != '\n')) {
			int c;
			while (((c = fgetc(fp)) != EOF) && (c != '\n')) toolong = 1;
		}

		// skip a blank or comment line
		const char *head = strline + strspn(strline, " \t\r\n");
		if ((*head == '\0') || (*head == '#')) continue;

		// delete "\n"
		if (strstr(strline, "\r\n") != NULL) {
			strline[strlen(strline) - 2] = '\0';
		}
		else if ((strstr(strline, "\r") != NULL) || (strstr(strline, "\n") != NULL)) {
			strline[strlen(strline) - 1] = '\0';
		}

		// "end" -> break
		if (!strncmp(strline, "end", 3)) break;

		// save "strline"
		strcpy(strsave, strline);

		// token ("strline" is destroyed) : 最初の "=" で分ける (前後の空白は要らない)。
		// token[0] = キー、token[1] = "="、token[2] 以降 = 値
		char *eq = (nline > 0) ? strchr(strline, '=') : NULL;
		int ntoken, err = 0;
		if (nline == 0) {
			ntoken = tokenize(strline, sep, token, MAXTOKEN);
		}
		else {
			if (eq != NULL) *eq = '\0';
			if ((eq == NULL) || (tokenize(strline, sep, token, MAXTOKEN) != 1)) {
				printf("*** warning : not a \"key = value\" line, ignored : %s\n", strsave);
				fprintf(fp_log, "*** warning : not a \"key = value\" line, ignored : %s\n", strsave);
				continue;
			}
			token[1] = eqstr;
			ntoken = 2 + tokenize(eq + 1, sep, &token[2], MAXTOKEN - 1);
			// '#' で始まる語から後ろは注釈 (名前の位置は除く)
			const int name = !strcmp(token[0], "mutual") ? 2 : (!strcmp(token[0], "inductor") || !strcmp(token[0], "sparam")) ? 1 : 0;
			int nt = 2 + name;
			while ((nt < ntoken) && (token[nt][0] != '#')) nt++;
			// 値が多すぎる、または行が長すぎるデータは切り捨てずに誤りにする
			if ((nt >= ntoken) && (toolong || (ntoken > MAXTOKEN))) err = 1;
			if (nt < ntoken) ntoken = nt;
			if (ntoken == 2) token[2] = nostr;
		}

		// keyword
		strcpy(strkey, token[0]);

		if      (nline == 0) {
			if (strcmp(strkey, "OpenPEEC")) {
				printf("%s\n", "*** not OpenPEEC data");
				return 1;
			}
		}
		else if (!strcmp(strkey, "title")) {
			const char *s = strchr(strsave, '=') + 1;
			while (*s == ' ' || *s == '\t') s++;
			strncpy(p->title, s, sizeof(p->title) - 1);
			err = 0;               // 語の数・長さの制限を受けない
		}
		else if (!strcmp(strkey, "resistor")) {
			if (ntoken < 5) err = 1;
			else {
				APPEND(p->res, p->nres, cres, rc_t);
				rc_t *e = &p->res[p->nres];
				e->n1 = nodeid(strkey, token[2], &err);
				e->n2 = nodeid(strkey, token[3], &err);
				e->val = num(strkey, token[4], &err);
				if (e->val <= 0) err = 1;
				updatemax(p, e->n1);
				updatemax(p, e->n2);
				if (!err) p->nres++;
			}
			if (err) {
				printf(errfmt2, "resistor");
				return 1;
			}
		}
		else if (!strcmp(strkey, "capacitor")) {
			if (ntoken < 5) err = 1;
			else {
				APPEND(p->cap, p->ncap, ccap, rc_t);
				rc_t *e = &p->cap[p->ncap];
				e->n1 = nodeid(strkey, token[2], &err);
				e->n2 = nodeid(strkey, token[3], &err);
				e->val = num(strkey, token[4], &err);
				// 負の容量も受け付ける (C = P^-1 を枝に分けた PEEC の等価回路では同じ
				// 導体のセル間の枝が負になることがある : spice 出力の読み戻し)。0 は拒否
				if (e->val == 0) err = 1;
				updatemax(p, e->n1);
				updatemax(p, e->n2);
				if (!err) p->ncap++;
			}
			if (err) {
				printf(errfmt2, "capacitor");
				return 1;
			}
		}
		else if (!strcmp(strkey, "inductor")) {
			if (ntoken < 6) err = 1;
			else {
				APPEND(p->ind, p->nind, cind, ind_t);
				ind_t *e = &p->ind[p->nind];
				strncpy(e->name, token[2], NAMELEN - 1);
				e->name[NAMELEN - 1] = '\0';
				e->n1 = nodeid(strkey, token[3], &err);
				e->n2 = nodeid(strkey, token[4], &err);
				e->val = num(strkey, token[5], &err);
				if (e->val <= 0) err = 1;
				updatemax(p, e->n1);
				updatemax(p, e->n2);
				if (!err) p->nind++;
			}
			if (err) {
				printf(errfmt2, "inductor");
				return 1;
			}
		}
		else if (!strcmp(strkey, "excitation")) {
			// excitation = ポート番号 (1 始まり) 振幅[A] [位相deg]
			if (ntoken < 4) err = 1;
			else {
				APPEND(p->exc, p->nexc, cexcit, exc_t);
				exc_t *e = &p->exc[p->nexc];
				e->port = nodeid(strkey, token[2], &err) - 1;
				e->amp = num(strkey, token[3], &err);
				e->phase = (ntoken > 4) ? num(strkey, token[4], &err) : 0;
				if (e->port < 0) err = 1;
				if (!err) p->nexc++;
			}
			if (err) {
				printf(errfmt2, "excitation");
				return 1;
			}
		}
		else if (!strcmp(strkey, "sparam")) {
			// sparam = Touchstone ファイル n1+ n1- [n2+ n2- ...] (端子対の数 = ポート数)
			if ((ntoken < 5) || (((ntoken - 3) % 2) != 0) || (strlen(token[2]) >= SP_FNLEN)) err = 1;
			else {
				APPEND(p->sb, p->nsb, csb, sblock_t);
				sblock_t *e = &p->sb[p->nsb];
				memset(e, 0, sizeof(sblock_t));
				strcpy(e->fn, token[2]);
				e->np = (ntoken - 3) / 2;
				e->node = (int *)malloc((size_t)(2 * e->np) * sizeof(int));
				for (int i = 0; i < 2 * e->np; i++) {
					e->node[i] = nodeid(strkey, token[3 + i], &err);
					updatemax(p, e->node[i]);
				}
				for (int i = 0; !err && (i < e->np); i++) {
					if (e->node[2 * i] == e->node[(2 * i) + 1]) err = 1;
				}
				p->nsb++;     // 失敗しても peec_free() が node を解放できるように数える
				if (!err) {
					char msg[512];
					if (sp_read(e, msg, sizeof(msg))) {
						printf("*** sparam : %s\n", msg);
						return 1;
					}
				}
			}
			if (err) {
				printf(errfmt2, "sparam");
				return 1;
			}
		}
		else if (!strcmp(strkey, "tline")) {
			// tline = n1 n2 n3 n4 Z0 遅延[s] [損失dB]
			// tline = n1 n2 n3 n4 rlgc 長さ[m] R[Ω/m] L[H/m] G[S/m] C[F/m] [Rs[Ω/(m√Hz)] [tanδ [内部L 0|1]]]
			// tline = n1 n2 n3 n4 coax 長さ[m] a[m] b[m] c[m] σ[S/m] [εr [tanδ [σs[S/m]]]]
			if (ntoken < 8) err = 1;
			else {
				APPEND(p->tl, p->ntl, ctl, tline_t);
				tline_t *e = &p->tl[p->ntl];
				memset(e, 0, sizeof(tline_t));
				e->n1 = nodeid(strkey, token[2], &err);
				e->n2 = nodeid(strkey, token[3], &err);
				e->n3 = nodeid(strkey, token[4], &err);
				e->n4 = nodeid(strkey, token[5], &err);
				if (!strcmp(token[6], "rlgc")) {
					if (ntoken < 12) err = 1;
					else {
						e->rlgc = 1;
						e->len = num(strkey, token[7], &err);
						e->r = num(strkey, token[8], &err);
						e->l = num(strkey, token[9], &err);
						e->g = num(strkey, token[10], &err);
						e->c = num(strkey, token[11], &err);
						e->rs = (ntoken >= 13) ? num(strkey, token[12], &err) : 0;
						e->tand = (ntoken >= 14) ? num(strkey, token[13], &err) : 0;
						e->rsx = (ntoken >= 15) ? inum(strkey, token[14], 0, 1, &err) : 0;
						if ((e->rsx < 0) || (e->rsx > 1)) err = 1;
						if ((e->len <= 0) || (e->l <= 0) || (e->c <= 0) || (e->r < 0) ||
						    (e->g < 0) || (e->rs < 0) || (e->tand < 0)) err = 1;
						// 参考値 (ログ用) : 損失を除いた Z0 と遅延
						if (!err) {
							e->z0 = sqrt(e->l / e->c);
							e->td = e->len * sqrt(e->l * e->c);
						}
						e->att = 1;
					}
				}
				else if (!strcmp(token[6], "coax")) {
					if (ntoken < 12) err = 1;
					else {
						e->rlgc = 2;
						e->len = num(strkey, token[7], &err);
						e->ra = num(strkey, token[8], &err);
						e->rb = num(strkey, token[9], &err);
						e->rc = num(strkey, token[10], &err);
						e->sigma = num(strkey, token[11], &err);
						const double epsr = (ntoken >= 13) ? num(strkey, token[12], &err) : 1;
						e->tand = (ntoken >= 14) ? num(strkey, token[13], &err) : 0;
						e->sigs = (ntoken >= 15) ? num(strkey, token[14], &err) : e->sigma;
						if ((e->len <= 0) || (e->ra <= 0) || (e->rb <= e->ra) || (e->rc <= e->rb) ||
						    (e->sigma <= 0) || (e->sigs <= 0) || (epsr < 1) || (e->tand < 0)) err = 1;
						if (!err) {
							const double lr = log(e->rb / e->ra);
							e->l = MU0 * lr / (2 * PI);
							e->c = 2 * PI * EPS0 * epsr / lr;
							e->z0 = sqrt(e->l / e->c);
							e->td = e->len * sqrt(e->l * e->c);
						}
						e->att = 1;
					}
				}
				else {
					e->z0 = num(strkey, token[6], &err);
					e->td = num(strkey, token[7], &err);
					const double db = (ntoken >= 9) ? num(strkey, token[8], &err) : 0;
					if ((e->z0 <= 0) || (e->td <= 0) || (db < 0)) err = 1;
					e->att = pow(10, -db / 20);
				}
				if ((e->n1 == e->n2) || (e->n3 == e->n4)) err = 1;
				updatemax(p, e->n1);
				updatemax(p, e->n2);
				updatemax(p, e->n3);
				updatemax(p, e->n4);
				if (!err) p->ntl++;
			}
			if (err) {
				printf(errfmt2, "tline");
				return 1;
			}
		}
		else if (!strcmp(strkey, "mtl")) {
			// mtl = 長さ[m] 基準1 基準2 a1 b1 [a2 b2 ...] (多導体の伝送線路)
			const int n = (ntoken - 5) / 2;
			if ((ntoken < 7) || (((ntoken - 5) % 2) != 0) || (n > MTL_MAXN)) err = 1;
			else {
				APPEND(p->ml, p->nml, cml, mtl_t);
				mtl_t *e = &p->ml[p->nml];
				memset(e, 0, sizeof(mtl_t));
				e->n = n;
				e->er = 1;
				e->len = num(strkey, token[2], &err);
				if (e->len <= 0) err = 1;
				e->node = (int *)malloc((size_t)((2 * n) + 2) * sizeof(int));
				e->l = (double *)calloc((size_t)6 * n * n, sizeof(double));
				e->c = &e->l[n * n];
				e->r = &e->l[2 * n * n];
				e->rs = &e->l[3 * n * n];
				e->g = &e->l[4 * n * n];
				e->cd = &e->l[5 * n * n];
				for (int i = 0; i < (2 * n) + 2; i++) {
					e->node[i] = nodeid(strkey, token[(i < 2 * n) ? (5 + i) : (3 + i - (2 * n))], &err);
					updatemax(p, e->node[i]);
				}
				for (int i = 0; i < 2 * n; i++) {
					if (e->node[i] == e->node[(2 * n) + (i % 2)]) err = 1;
				}
				p->nml++;     // 失敗しても peec_free() が解放できるように数える
			}
			if (err) {
				printf(errfmt2, "mtl");
				return 1;
			}
		}
		else if (!strcmp(strkey, "mtl_l") || !strcmp(strkey, "mtl_c") || !strcmp(strkey, "mtl_r") ||
		         !strcmp(strkey, "mtl_rs") || !strcmp(strkey, "mtl_g")) {
			// 単位長さあたりの行列の下三角 (m11 m21 m22 m31 ...)。直前の mtl に付く
			mtl_t *e = (p->nml > 0) ? &p->ml[p->nml - 1] : NULL;
			if ((e == NULL) || (ntoken != 2 + ((e->n * (e->n + 1)) / 2))) {
				printf(errfmt2, strkey);
				return 1;
			}
			double *a = !strcmp(strkey, "mtl_l") ? e->l : !strcmp(strkey, "mtl_c") ? e->c :
			            !strcmp(strkey, "mtl_r") ? e->r : !strcmp(strkey, "mtl_rs") ? e->rs : e->g;
			for (int i = 0, k = 2; i < e->n; i++) {
				for (int j = 0; j <= i; j++, k++) a[(i * e->n) + j] = a[(j * e->n) + i] = num(strkey, token[k], &err);
			}
			if (a == e->l) e->setl = 1;
			if (a == e->c) e->setc = 1;
			if ((a == e->r) || (a == e->rs)) e->setr = 1;
		}
		else if (!strcmp(strkey, "mtl_wire")) {
			// mtl_wire = x1 y1 r1 [x2 y2 r2 ...] (信号導体の断面。直前の mtl に付く)
			mtl_t *e = (p->nml > 0) ? &p->ml[p->nml - 1] : NULL;
			if ((e == NULL) || (ntoken != 2 + (3 * e->n))) {
				printf(errfmt2, strkey);
				return 1;
			}
			for (int i = 0; i < 3 * e->n; i++) e->wx[i] = num(strkey, token[2 + i], &err);
			e->nwx = e->n;
		}
		else if (!strcmp(strkey, "mtl_bar")) {
			// mtl_bar = x1 y1 w1 t1 [x2 y2 w2 t2 ...] (信号導体の断面が矩形。x 方向の幅 w、y 方向の厚さ t)
			mtl_t *e = (p->nml > 0) ? &p->ml[p->nml - 1] : NULL;
			if ((e == NULL) || (ntoken != 2 + (4 * e->n))) {
				printf(errfmt2, strkey);
				return 1;
			}
			for (int i = 0; i < 4 * e->n; i++) e->bx[i] = num(strkey, token[2 + i], &err);
			e->bar = 1;
		}
		else if (!strcmp(strkey, "mtl_sub")) {
			// mtl_sub = 厚さ εr [tanδ] (地板の上の誘電体の層。繰り返すと上へ重なる)
			mtl_t *e = (p->nml > 0) ? &p->ml[p->nml - 1] : NULL;
			if ((e == NULL) || (e->nsub >= MTL_MAXSUB) || (ntoken < 4) || (ntoken > 5) || !(num(strkey, token[2], &err) > 0) || !(num(strkey, token[3], &err) >= 1) ||
			    ((ntoken == 5) && !(num(strkey, token[4], &err) >= 0))) {
				printf(errfmt2, strkey);
				return 1;
			}
			for (int i = 2; i < ntoken; i++) e->sub[e->nsub][i - 2] = num(strkey, token[i], &err);
			e->nsub++;
		}
		else if (!strcmp(strkey, "mtl_ref")) {
			// mtl_ref = plane / wire x y r / shield R [厚さ] / bar x y w t (基準導体)
			mtl_t *e = (p->nml > 0) ? &p->ml[p->nml - 1] : NULL;
			const int ref = (!strcmp(token[2], "plane") && (ntoken == 3)) ? 1 :
			                (!strcmp(token[2], "wire") && (ntoken == 6)) ? 2 :
			                (!strcmp(token[2], "shield") && ((ntoken == 4) || ((ntoken == 5) && (num(strkey, token[4], &err) > 0)))) ? 3 :
			                (!strcmp(token[2], "bar") && (ntoken == 7)) ? 4 : 0;
			if ((e == NULL) || (ref == 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			e->ref = ref;
			for (int i = 3; i < ntoken; i++) {
				if (ref == 4) e->bx[(4 * e->n) + i - 3] = num(strkey, token[i], &err);
				else e->refp[i - 3] = num(strkey, token[i], &err);
			}
		}
		else if (!strcmp(strkey, "mtl_er") || !strcmp(strkey, "mtl_sigma")) {
			// mtl_er = εr / mtl_sigma = σ [σ基準]
			mtl_t *e = (p->nml > 0) ? &p->ml[p->nml - 1] : NULL;
			const int iser = !strcmp(strkey, "mtl_er");
			const double v1 = num(strkey, token[2], &err), v2 = (ntoken > 3) ? num(strkey, token[3], &err) : v1;
			if ((e == NULL) || (ntoken > (iser ? 3 : 4)) || !(v1 > 0) || !(v2 > 0) || (iser && (v1 < 1))) {
				printf(errfmt2, strkey);
				return 1;
			}
			if (iser) e->er = v1;
			else {
				e->sig = v1;
				e->sigr = v2;
			}
		}
		else if (!strcmp(strkey, "tline_diel") || !strcmp(strkey, "mtl_diel")) {
			// tline_diel / mtl_diel = f0 [f1 f2] (直前の線路の tanδ を因果的な広帯域 Debye 分散にする)
			const int ist = !strcmp(strkey, "tline_diel");
			double *fd = ist ? ((p->ntl > 0) ? p->tl[p->ntl - 1].fd : NULL) : ((p->nml > 0) ? p->ml[p->nml - 1].fd : NULL);
			const double f1 = (ntoken > 3) ? num(strkey, token[3], &err) : 1e3, f2 = (ntoken > 4) ? num(strkey, token[4], &err) : 1e12;
			const double f0 = num(strkey, token[2], &err);
			int bad = (fd == NULL) || ((ntoken != 3) && (ntoken != 5)) || !(f1 > 0) || !(f0 > f1) || !(f2 > f0);
			if (!bad) {
				fd[0] = f0;
				fd[1] = f1;
				fd[2] = f2;
				// tline は tanδ がもう決まっている (mtl は mtl_check で調べる)
				const tline_t *t = ist ? &p->tl[p->ntl - 1] : NULL;
				if (ist && (!t->rlgc || !(t->tand > 0) || !(1 + (t->tand * diel_hinf(fd)) > 0))) bad = 1;
			}
			if (bad) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "mtl_skin")) {
			// mtl_skin = 0 / 1 (1 = 円柱導体の中の渦電流まで解いた周波数依存の Zs)
			if ((p->nml == 0) || (strcmp(token[2], "0") && strcmp(token[2], "1"))) {
				printf(errfmt2, strkey);
				return 1;
			}
			p->ml[p->nml - 1].skin = inum(strkey, token[2], 0, 1, &err);
		}
		else if (!strcmp(strkey, "mtl_coat")) {
			// mtl_coat = b1 εr1 [b2 εr2 ...] (絶縁被覆の外半径と比誘電率。n + 1 組なら最後は基準の丸線)
			mtl_t *e = (p->nml > 0) ? &p->ml[p->nml - 1] : NULL;
			// 2 行目からは外側の層 (組の数は 1 行目と同じ)
			if ((e == NULL) || ((ntoken != 2 + (2 * e->n)) && (ntoken != 4 + (2 * e->n))) ||
			    (e->nlay >= MTL_MAXLAY) || ((e->nlay > 0) && (e->ncoat != (ntoken - 2) / 2))) {
				printf(errfmt2, strkey);
				return 1;
			}
			e->ncoat = (ntoken - 2) / 2;
			for (int i = 0; i < 2 * e->ncoat; i++) e->coat[e->nlay][i] = num(strkey, token[2 + i], &err);
			e->nlay++;
		}
		else if (!strcmp(strkey, "mtl_tand")) {
			// mtl_tand = tanδ [tanδ被覆 (内側の層から) ...]
			mtl_t *e = (p->nml > 0) ? &p->ml[p->nml - 1] : NULL;
			int bad = (e == NULL) || (ntoken > 3 + MTL_MAXLAY);
			if (!bad) {
				e->tand = e->tandc = num(strkey, token[2], &err);
				if (e->tand < 0) bad = 1;
				for (int l = 0; l < MTL_MAXLAY; l++) {
					e->tandl[l] = (ntoken > 3 + l) ? num(strkey, token[3 + l], &err) : ((l > 0) ? e->tandl[l - 1] : e->tand);
					if (e->tandl[l] < 0) bad = 1;
					if (e->tandl[l] != e->tand) e->tandc = e->tandl[l];
				}
				e->ntandl = (ntoken > 3) ? (ntoken - 3) : 0;
			}
			if (bad) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "mutual")) {
			if (ntoken < 5) err = 1;
			else {
				APPEND(p->mut, p->nmut, cmut, mut_t);
				mut_t *e = &p->mut[p->nmut];
				strncpy(e->name1, token[2], NAMELEN - 1);
				e->name1[NAMELEN - 1] = '\0';
				strncpy(e->name2, token[3], NAMELEN - 1);
				e->name2[NAMELEN - 1] = '\0';
				e->k = num(strkey, token[4], &err);
				e->l1 = e->l2 = -1;
				// 0 < |k| <= 1 (負の k はドットの向きの反転 = 逆向きの結合。
				// PEEC の部分相互インダクタンスは区間の向きで負になる : spice 出力の読み戻し)
				if ((e->k == 0) || (fabs(e->k) > 1)) err = 1;
				if (!err) p->nmut++;
			}
			if (err) {
				printf(errfmt2, "mutual");
				return 1;
			}
		}
		else if (!strcmp(strkey, "vsource") || !strcmp(strkey, "isource")) {
			if (ntoken < 5) err = 1;
			else {
				APPEND(p->src, p->nsrc, csrc, src_t);
				src_t *e = &p->src[p->nsrc];
				e->isvsrc = !strcmp(strkey, "vsource");
				e->n1 = nodeid(strkey, token[2], &err);
				e->n2 = nodeid(strkey, token[3], &err);
				e->amp = num(strkey, token[4], &err);
				e->phase = (ntoken > 5) ? num(strkey, token[5], &err) : 0;
				e->ibr = -1;
				updatemax(p, e->n1);
				updatemax(p, e->n2);
				if (!err) p->nsrc++;
			}
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "node")) {
			if (ntoken < 6) err = 1;
			else {
				APPEND(p->ncid, p->nnodexyz, cnode, int);
				// 座標配列は id 配列と同じ個数だけ伸ばす
				if (grow_xyz(p, cnode)) return 1;
				p->ncid[p->nnodexyz] = nodeid(strkey, token[2], &err);
				for (int k = 0; k < 3; k++) {
					p->ncxyz[3 * p->nnodexyz + k] = num(strkey, token[3 + k], &err);
				}
				updatemax(p, p->ncid[p->nnodexyz]);
				if (!err) p->nnodexyz++;
			}
			if (err) {
				printf(errfmt2, "node");
				return 1;
			}
		}
		else if (!strcmp(strkey, "wire") || !strcmp(strkey, "bar")) {
			// wire = x1 y1 z1 x2 y2 z2 半径     導電率 分割数 [断面分割数]
			// bar  = x1 y1 z1 x2 y2 z2 幅 厚さ  導電率 分割数 [分割数w [分割数t]]
			const int isbar = !strcmp(strkey, "bar");
			if (ntoken < (isbar ? 12 : 11)) err = 1;
			else {
				APPEND(p->wire, p->nwire, cwire, wire_t);
				wire_t *e = &p->wire[p->nwire];
				memset(e, 0, sizeof(wire_t));
				for (int k = 0; k < 3; k++) {
					e->x1[k] = num(strkey, token[2 + k], &err);
					e->x2[k] = num(strkey, token[5 + k], &err);
				}
				if (isbar) {
					e->shape = SHAPE_BAR;
					e->width = num(strkey, token[8], &err);
					e->thick = num(strkey, token[9], &err);
					e->sigma = num(strkey, token[10], &err);
					e->ndiv = count(strkey, token[11], &err);
					e->ndivw = (ntoken >= 13) ? count(strkey, token[12], &err) : 1;
					e->ndivt = (ntoken >= 14) ? count(strkey, token[13], &err) : 1;
					if ((e->width <= 0) || (e->thick <= 0) || (e->ndivw < 1) || (e->ndivt < 1)) err = 1;
				}
				else {
					e->shape = SHAPE_ROUND;
					e->radius = num(strkey, token[8], &err);
					e->sigma = num(strkey, token[9], &err);
					e->ndiv = count(strkey, token[10], &err);
					// 断面分割 (n x n 格子のうち円内のセル。1 = 分割しない)
					e->ndivw = (ntoken >= 12) ? count(strkey, token[11], &err) : 1;
					if ((e->radius <= 0) || (e->ndivw < 1)) err = 1;
				}
				const double dx = e->x2[0] - e->x1[0];
				const double dy = e->x2[1] - e->x1[1];
				const double dz = e->x2[2] - e->x1[2];
				const double len = sqrt((dx * dx) + (dy * dy) + (dz * dz));
				if ((e->sigma < 0) || (e->ndiv < 1) || (len <= 0)) err = 1;
				if (!err) p->nwire++;
			}
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "helix")) {
			// helix = cx cy cz ax ay az sx sy sz ピッチ 巻数 半径 導電率 分割数 [n1 n2]
			//   c : 軸上の点、ax : 軸方向、s : 始点 (導体上、コイル半径は s と軸の距離)
			//   ピッチ : 1 周あたりの軸方向の進み (負 = 左巻き、0 = 平面ループ)
			//   分割数 : 1 周あたりの区間数 (巻数が小数なら ceil(分割数 x 巻数) 区間)
			//   n1 n2 : 始点・終点に付けるノード id (省略可)
			if (ntoken < 16) err = 1;
			else {
				APPEND(p->helix, p->nhelix, chelix, helix_t);
				helix_t *h = &p->helix[p->nhelix];
				memset(h, 0, sizeof(helix_t));
				for (int k = 0; k < 3; k++) {
					h->c[k] = num(strkey, token[2 + k], &err);
					h->ax[k] = num(strkey, token[5 + k], &err);
					h->s[k] = num(strkey, token[8 + k], &err);
				}
				h->pitch = num(strkey, token[11], &err);
				h->turns = num(strkey, token[12], &err);
				const double a = num(strkey, token[13], &err);
				const double sigma = num(strkey, token[14], &err);
				const int ndiv = count(strkey, token[15], &err);
				h->nstart = (ntoken >= 17) ? nodeid(strkey, token[16], &err) : -1;
				h->nend = (ntoken >= 18) ? nodeid(strkey, token[17], &err) : -1;
				if ((h->turns <= 0) || (a <= 0) || (sigma < 0) || (ndiv < 1)) err = 1;
				if (!err) err = helix_expand(p, h, a, sigma, ndiv, &cwire, &cnode);
				if (!err) p->nhelix++;
			}
			if (err) {
				printf(errfmt2, "helix");
				return 1;
			}
		}
		else if (!strcmp(strkey, "plate")) {
			// plate = ox oy oz  ax ay az  bx by bz  厚さ 導電率 ndiv_a ndiv_b [ndiv_t]
			// ndiv_t (省略時 1) >= 2 で厚み方向にも分割する (体積セル)
			if (ntoken < 15) err = 1;
			else {
				APPEND(p->plate, p->nplate, cplate, plate_t);
				plate_t *e = &p->plate[p->nplate];
				memset(e, 0, sizeof(plate_t));
				for (int k = 0; k < 3; k++) {
					e->org[k] = num(strkey, token[2 + k], &err);
					e->ea[k] = num(strkey, token[5 + k], &err);
					e->eb[k] = num(strkey, token[8 + k], &err);
				}
				e->thick = num(strkey, token[11], &err);
				e->sigma = num(strkey, token[12], &err);
				e->ndiva = count(strkey, token[13], &err);
				e->ndivb = count(strkey, token[14], &err);
				e->ndivt = (ntoken >= 16) ? count(strkey, token[15], &err) : 1;
				const double la = sqrt((e->ea[0] * e->ea[0]) + (e->ea[1] * e->ea[1]) + (e->ea[2] * e->ea[2]));
				const double lb = sqrt((e->eb[0] * e->eb[0]) + (e->eb[1] * e->eb[1]) + (e->eb[2] * e->eb[2]));
				const double ab = (e->ea[0] * e->eb[0]) + (e->ea[1] * e->eb[1]) + (e->ea[2] * e->eb[2]);
				if ((la <= 0) || (lb <= 0) || (e->thick <= 0) || (e->sigma < 0)
				 || (e->ndiva < 1) || (e->ndivb < 1) || (e->ndivt < 1)) err = 1;
				// 2 辺は直交していること (矩形セルを前提にしている)
				if (!err && (fabs(ab) > 1e-9 * la * lb)) {
					printf("%s\n", "*** plate : the two edge vectors must be perpendicular");
					return 1;
				}
				if (!err) p->nplate++;
			}
			if (err) {
				printf(errfmt2, "plate");
				return 1;
			}
		}
		else if (!strcmp(strkey, "dielectric")) {
			// dielectric = ox oy oz  ax ay az  bx by bz  厚さ epsr
			//              ndiv_a ndiv_b ndiv_t [tand [eps_inf 分散]]
			// org を底面として法線 (ea x eb) 方向へ thick 押し出した直方体。
			// tand (省略時 0) は誘電正接 : epsr* = epsr (1 - j tand)。
			//
			// eps_inf の後ろに分散を書くと多極分散になる (どの極も因果的で
			// Kramers-Kronig を満たす)。2 通りの書き方を残り語数で判別する :
			//
			//   f_relax                     (1 語)  単極 Debye : 強度は epsr - eps_inf
			//   極の並び                    (それ以外) 多極 : 強度を明示
			//
			// 極の並びは次の 2 種類を任意の順・組合せで書ける :
			//
			//   f_k de_k                    Debye 極   de_k/(1 + j f/f_k)
			//   lorentz f_k de_k g_k        Lorentz 極 de_k f_k^2/(f_k^2 - f^2 + j f g_k)
			//
			//   epsr*(f) = eps_inf + sum_k (極の寄与)
			//
			// Lorentz 極は共振周波数 f_k、減衰幅 g_k [Hz] (> 0。Q = f_k/g_k で、
			// 高 Q では損失ピークの半値全幅にほぼ等しい) の共振型で、
			// f_k の少し上では epsr' が 1 を割り負にもなる (Debye では
			// 起きない)。どちらの極も f -> 0 で de_k に戻るので、直流極限
			// eps_inf + sum de_k が epsr と一致している必要がある (書き間違いを
			// 静かに通さないため一致を要求する)。損失は極が生むので定数 tand
			// との併用は二重計上 : tand = 0 を書くこと。
			if (ntoken < 16) err = 1;
			else {
				APPEND(p->diel, p->ndiel, cdiel, diel_t);
				diel_t *e = &p->diel[p->ndiel];
				memset(e, 0, sizeof(diel_t));
				for (int k = 0; k < 3; k++) {
					e->org[k] = num(strkey, token[2 + k], &err);
					e->ea[k] = num(strkey, token[5 + k], &err);
					e->eb[k] = num(strkey, token[8 + k], &err);
				}
				e->thick = num(strkey, token[11], &err);
				e->epsr = num(strkey, token[12], &err);
				e->ndiva = count(strkey, token[13], &err);
				e->ndivb = count(strkey, token[14], &err);
				e->ndivt = count(strkey, token[15], &err);
				e->tand = (ntoken >= 17) ? num(strkey, token[16], &err) : 0;
				if (e->tand < 0) err = 1;
				if ((ntoken >= 19) && diel_poles(token, ntoken, 17, "dielectric", e, &err)) return 1;
				const double la = sqrt((e->ea[0] * e->ea[0]) + (e->ea[1] * e->ea[1]) + (e->ea[2] * e->ea[2]));
				const double lb = sqrt((e->eb[0] * e->eb[0]) + (e->eb[1] * e->eb[1]) + (e->eb[2] * e->eb[2]));
				const double ab = (e->ea[0] * e->eb[0]) + (e->ea[1] * e->eb[1]) + (e->ea[2] * e->eb[2]);
				if ((la <= 0) || (lb <= 0) || (e->thick <= 0) || (e->epsr < 1)
				 || (e->ndiva < 1) || (e->ndivb < 1) || (e->ndivt < 1)) err = 1;
				if (!err && (fabs(ab) > 1e-9 * la * lb)) {
					printf("%s\n", "*** dielectric : the two edge vectors must be perpendicular");
					return 1;
				}
				// epsr = 1 は真空と同じ : セルを作らない (完全に無効果、空気と bit 一致)。
				// ただし導電性 (Drude / 導電率) があれば epsr = 1 でも電流が流れる
				int cond = 0;
				for (int k = 0; k < e->npole; k++) {
					if ((e->pkind[k] == POLE_DRUDE) || (e->pkind[k] == POLE_SIGMA)) cond = 1;
				}
				if (!err && ((e->epsr > 1) || cond)) p->ndiel++;
			}
			if (err) {
				printf(errfmt2, "dielectric");
				return 1;
			}
		}
		else if (!strcmp(strkey, "dball") || !strcmp(strkey, "drod")) {
			// dball = cx cy cz 半径 分割  epsr [tand [eps_inf 分散]]
			// drod  = x1 y1 z1 x2 y2 z2 半径 内半径 分割(軸 周 端面)  epsr [tand [eps_inf 分散]]
			const int ball = !strcmp(strkey, "dball");
			const int it = ball ? 7 : 13;          // epsr の位置
			APPEND(p->dbody, p->ndbody, cdb, dbody_t);
			dbody_t *b = &p->dbody[p->ndbody];
			memset(b, 0, sizeof(dbody_t));
			if (ntoken <= it) err = 1;
			else {
				b->kind = ball ? DBODY_BALL : DBODY_ROD;
				for (int k = 0; k < 3; k++) {
					b->c1[k] = num(strkey, token[2 + k], &err);
					if (!ball) b->c2[k] = num(strkey, token[5 + k], &err);
				}
				b->r = num(strkey, token[ball ? 5 : 8], &err);
				if (!ball) b->ri = num(strkey, token[9], &err);
				for (int k = 0; k < (ball ? 1 : 3); k++) b->n[k] = count(strkey, token[(ball ? 6 : 10) + k], &err);
				b->mat.epsr = num(strkey, token[it], &err);
				b->mat.tand = (ntoken > it + 1) ? num(strkey, token[it + 1], &err) : 0;
				if ((b->r <= 0) || (b->ri < 0) || (b->ri >= b->r) || (b->mat.epsr < 1) || (b->mat.tand < 0)) err = 1;
				if ((b->n[0] < 1) || (b->n[0] > 1000)) err = 1;
				if (!ball && ((b->n[1] < 3) || (b->n[1] > 1000) || (b->n[2] < 1) || (b->n[2] > 1000)
				 || ((b->c1[0] == b->c2[0]) && (b->c1[1] == b->c2[1]) && (b->c1[2] == b->c2[2])))) err = 1;
				if (ntoken == it + 3) err = 1;         // eps_inf だけで極が無い
				if ((ntoken > it + 3) && diel_poles(token, ntoken, it + 2, strkey, &b->mat, &err)) return 1;
			}
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
			p->ndbody++;
		}
		else if (!strcmp(strkey, "mball") || !strcmp(strkey, "mrod") || !strcmp(strkey, "mprism")) {
			// mball = cx cy cz 半径 分割  μr [tanδμ [μ_inf 分散]]   (分散の書式は dielectric と同じ。Debye と Lorentz だけ)
			// mrod  = x1 y1 z1 x2 y2 z2 半径 内半径 分割(軸 周 端面)  μr [tanδμ [μ_inf 分散]]   (内半径 > 0 = 環状の芯)
			// mprism = x0 y0 z0 ux uy uz vx vy vz 厚さ 辺長  μr [tanδμ [μ_inf 分散]]   (外形は続く mpath の行。u x v の向きへ押し出す)
			const int ball = !strcmp(strkey, "mball"), prism = !strcmp(strkey, "mprism");
			const int it = ball ? 7 : 13;          // μr の位置
			APPEND(p->mbody, p->nmbody, cmb, dbody_t);
			dbody_t *b = &p->mbody[p->nmbody];
			memset(b, 0, sizeof(dbody_t));
			if (ntoken <= it) err = 1;
			else {
				b->kind = ball ? DBODY_BALL : prism ? DBODY_PRISM : DBODY_ROD;
				b->grade = !ball;
				for (int k = 0; k < 3; k++) {
					b->c1[k] = num(strkey, token[2 + k], &err);
					if (!ball && !prism) b->c2[k] = num(strkey, token[5 + k], &err);
				}
				if (prism) {
					double l[2], uv = 0;
					for (int k = 0; k < 6; k++) b->ax[k / 3][k % 3] = num(strkey, token[5 + k], &err);
					for (int m = 0; m < 2; m++) l[m] = sqrt((b->ax[m][0] * b->ax[m][0]) + (b->ax[m][1] * b->ax[m][1]) + (b->ax[m][2] * b->ax[m][2]));
					for (int k = 0; k < 3; k++) uv += b->ax[0][k] * b->ax[1][k];
					if (!(l[0] > 0) || !(l[1] > 0) || (fabs(uv) > 1e-9 * l[0] * l[1])) err = 1;
					for (int k = 0; !err && (k < 6); k++) b->ax[k / 3][k % 3] /= l[k / 3];
					for (int k = 0; k < 3; k++) b->ax[2][k] = (b->ax[0][(k + 1) % 3] * b->ax[1][(k + 2) % 3]) - (b->ax[0][(k + 2) % 3] * b->ax[1][(k + 1) % 3]);
					b->thick = num(strkey, token[11], &err);
					b->h = num(strkey, token[12], &err);
					if ((b->thick <= 0) || (b->h <= 0)) err = 1;
					b->r = b->n[0] = 1;        // 半径は prism_check() が外形から決める
				}
				else b->r = num(strkey, token[ball ? 5 : 8], &err);
				if (!ball && !prism) b->ri = num(strkey, token[9], &err);
				for (int k = 0; !prism && (k < (ball ? 1 : 3)); k++) b->n[k] = count(strkey, token[(ball ? 6 : 10) + k], &err);
				const int tab = !strcmp(token[it], "table");
				b->mat.epsr = tab ? 2 : num(strkey, token[it], &err);
				b->mat.tand = (!tab && (ntoken > it + 1)) ? num(strkey, token[it + 1], &err) : 0;
				if ((b->r <= 0) || (b->ri < 0) || (b->ri >= b->r) || (b->mat.epsr < 1) || (b->mat.epsr > 1e6) || (b->mat.tand < 0)) err = 1;
				if ((b->n[0] < 1) || (b->n[0] > 1000)) err = 1;
				if (!ball && !prism && ((b->n[1] < 6) || (b->n[1] > 1000) || (b->n[2] < 1) || (b->n[2] > 1000)
				 || ((b->c1[0] == b->c2[0]) && (b->c1[1] == b->c2[1]) && (b->c1[2] == b->c2[2])))) err = 1;
				if (tab) {
					// table ファイル [Hz|kHz|MHz|GHz] : 透磁率の表
					static const char *const uname[4] = {"Hz", "kHz", "MHz", "GHz"};
					static const double uval[4] = {1, 1e3, 1e6, 1e9};
					double unit = (ntoken == it + 2) ? 1 : 0;
					for (int k = 0; (ntoken == it + 3) && (k < 4); k++) {
						if (!strcmp(token[it + 2], uname[k])) unit = uval[k];
					}
					if (unit == 0) err = 1;
					if (!err) {
						char msg[BUFSIZ];
						p->nmbody++;     // 失敗しても peec_free() が表を解放できるように数える
						if (mu_table_read(b, token[it + 1], unit, msg, sizeof(msg))) {
							printf("*** %s : %s\n", strkey, msg);
							return 1;
						}
						p->nmbody--;     // 下で数え直す
					}
				}
				else if (ntoken == it + 3) err = 1;    // μ_inf だけで極が無い
				if (!err && (ntoken > it + 3)) {
					if (diel_poles(token, ntoken, it + 2, strkey, &b->mat, &err)) return 1;
					for (int k = 0; !err && (k < b->mat.npole); k++) {
						if ((b->mat.pkind[k] == POLE_DEBYE) || (b->mat.pkind[k] == POLE_LORENTZ)) continue;
						printf("*** %s : only Debye and Lorentz terms describe a permeability (no drude / sigma)\n", strkey);
						return 1;
					}
				}
			}
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
			// μr = 1 で損失も無ければ空気と同じ (物体を作らない)。χ が 1e-8 以下は丸めと区別できない (N/χ に V が埋もれる)
			// mprism は外形の行を受け取るために残し、読み終えてから捨てる
			if (prism || (b->mat.epsr - 1 > 1e-8) || (b->mat.tand > 1e-8)) p->nmbody++;
			inprism = prism;
		}
		else if (!strcmp(strkey, "mpath")) {
			// mpath = line u v [u v ...]  /  arc 中心u 中心v 半径 角1 角2 分割   (直前の mprism の輪郭に点を足す。終点と始点は自動で結ぶ)
			// mpath = hole   (ここから先は窓 (穴) の輪郭。窓ごとに 1 行)
			const int line = (ntoken > 2) && !strcmp(token[2], "line"), arc = (ntoken > 2) && !strcmp(token[2], "arc");
			if (!inprism) {
				printf("%s\n", "*** mpath must follow an mprism line");
				return 1;
			}
			dbody_t *b = &p->mbody[p->nmbody - 1];
			if ((ntoken == 3) && !strcmp(token[2], "hole")) {
				if (b->nhole >= PRISM_MAXHOLE) {
					printf("*** mpath : more than %d holes\n", PRISM_MAXHOLE);
					return 1;
				}
				b->cst[++b->nhole] = b->npoly;
				continue;
			}
			int m = 0;
			double a[5] = {0, 0, 0, 0, 0};
			if (line && (ntoken >= 5) && (ntoken % 2 == 1)) m = (ntoken - 3) / 2;
			else if (arc && (ntoken == 9)) {
				for (int k = 0; k < 5; k++) a[k] = num(strkey, token[3 + k], &err);
				m = count(strkey, token[8], &err);
				if ((a[2] <= 0) || (a[3] == a[4]) || (fabs(a[4] - a[3]) > 360) || (fabs(a[4] - a[3]) >= 120.0 * m)) err = 1;
				m++;
			}
			else err = 1;
			if (!err && (b->npoly + m > 2000)) {
				printf("%s\n", "*** mpath : more than 2000 points");
				return 1;
			}
			double *q = err ? NULL : (double *)realloc(b->poly, (size_t)2 * (b->npoly + m) * sizeof(double));
			if (!err && (q == NULL)) {
				printf("%s\n", "*** memory allocation error (mpath)");
				return 1;
			}
			if (!err) b->poly = q;
			for (int k = 0; !err && (k < m); k++) {
				q = &b->poly[2 * (b->npoly + k)];
				if (line) {
					q[0] = num(strkey, token[3 + (2 * k)], &err);
					q[1] = num(strkey, token[4 + (2 * k)], &err);
					continue;
				}
				// 両端は円弧の上 (空隙の幅やほかの辺とのつながりが変わらない)。途中の点を少し外に置いて、扇形の面積を円弧と同じにする
				// (外の点の半径の比 x : (n - 2) x² + 2 x = n d/sin d、1 周なら全部の点で x² = d/sin d)
				const int n = m - 1, full = (fabs(a[4] - a[3]) >= 360);
				const double d = (a[4] - a[3]) / n * PI / 180, e = d / sin(d), t = (a[3] * PI / 180) + (d * k);
				const double x = full ? sqrt(e) : (n == 2) ? e : ((sqrt(1 + ((n - 2) * (n * e))) - 1) / (n - 2));
				const double r = a[2] * ((!full && ((k == 0) || (k == n))) ? 1 : x);
				q[0] = a[0] + (r * cos(t));
				q[1] = a[1] + (r * sin(t));
			}
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
			b->npoly += m;
		}
		else if (!strcmp(strkey, "quad")) {
			// quad = x1 y1 z1  x2 y2 z2  x3 y3 z3  x4 y4 z4  厚さ 導電率 分割a 分割b [分割t]
			// 凸な一般四辺形 (頂点は一周順)。双一次写像の構造格子で分割する。
			// 分割 a は辺 1-2 (と 4-3)、分割 b は辺 1-4 (と 2-3) の方向。
			if (ntoken < 18) err = 1;
			else {
				APPEND(p->panel, p->npanel, cpanel, panel_t);
				panel_t *e = &p->panel[p->npanel];
				memset(e, 0, sizeof(panel_t));
				e->kind = PANEL_QUAD;
				for (int k = 0; k < 12; k++) {
					e->v[k] = num(strkey, token[2 + k], &err);
				}
				e->thick = num(strkey, token[14], &err);
				e->sigma = num(strkey, token[15], &err);
				e->ndiva = count(strkey, token[16], &err);
				e->ndivb = count(strkey, token[17], &err);
				e->ndivt = (ntoken >= 19) ? count(strkey, token[18], &err) : 1;
				if ((e->thick <= 0) || (e->sigma < 0)
				 || (e->ndiva < 1) || (e->ndivb < 1) || (e->ndivt < 1)) err = 1;
				// 平面性と凸性 (双一次格子と双対セルの前提)
				if (!err) {
					double nrm[3] = {0, 0, 0};
					double size = 0;
					for (int k = 0; k < 4; k++) {
						const double *a = &e->v[3 * k];
						const double *b = &e->v[3 * ((k + 1) % 4)];
						nrm[0] += (a[1] * b[2]) - (a[2] * b[1]);
						nrm[1] += (a[2] * b[0]) - (a[0] * b[2]);
						nrm[2] += (a[0] * b[1]) - (a[1] * b[0]);
					}
					const double nl = sqrt((nrm[0] * nrm[0]) + (nrm[1] * nrm[1]) + (nrm[2] * nrm[2]));
					if (nl <= 0) err = 1;
					for (int k = 0; !err && (k < 4); k++) {
						const double *a = &e->v[3 * k];
						const double *b = &e->v[3 * ((k + 1) % 4)];
						const double *c = &e->v[3 * ((k + 2) % 4)];
						double u[3], w[3], x[3];
						for (int i = 0; i < 3; i++) {
							u[i] = b[i] - a[i];
							w[i] = c[i] - b[i];
						}
						const double ul = sqrt((u[0] * u[0]) + (u[1] * u[1]) + (u[2] * u[2]));
						if (ul > size) size = ul;
						double d0 = 0;
						for (int i = 0; i < 3; i++) {
							d0 += (b[i] - e->v[i]) * nrm[i] / nl;
						}
						if (fabs(d0) > 1e-9 * (size + fabs(d0))) {
							printf("%s\n", "*** quad : vertices must be coplanar");
							return 1;
						}
						x[0] = (u[1] * w[2]) - (u[2] * w[1]);
						x[1] = (u[2] * w[0]) - (u[0] * w[2]);
						x[2] = (u[0] * w[1]) - (u[1] * w[0]);
						if (((x[0] * nrm[0]) + (x[1] * nrm[1]) + (x[2] * nrm[2])) <= 0) {
							printf("%s\n", "*** quad : must be convex (vertices in cyclic order)");
							return 1;
						}
					}
				}
				if (!err) p->npanel++;
			}
			if (err) {
				printf(errfmt2, "quad");
				return 1;
			}
		}
		else if (!strcmp(strkey, "tube")) {
			// tube = cx cy cz  ax ay az  sx sy sz  厚さ 導電率 面数 分割z [分割c [半径比]]
			// 円筒・円錐台の側面を平面の quad に展開する (頂点が円の上)。軸は c から a (長さも a)、
			// s = 端の縁の始点 (半径 = s と軸の距離、+a に対して右ねじに回る)。もう一方の端の半径は 半径比 倍
			const int nf = (ntoken >= 15) ? count(strkey, token[13], &err) : 0;
			double c[3], a[3], u[3], v[3];
			if (ntoken < 15) err = 1;
			else {
				double al = 0, us = 0, ul = 0;
				for (int k = 0; k < 3; k++) {
					c[k] = num(strkey, token[2 + k], &err);
					a[k] = num(strkey, token[5 + k], &err);
					u[k] = num(strkey, token[8 + k], &err) - c[k];
					al += a[k] * a[k];
					us += u[k] * a[k];
				}
				const double ratio = (ntoken >= 17) ? num(strkey, token[16], &err) : 1;
				if (!(al > 0) || !(ratio > 0) || (nf < 3)) err = 1;
				for (int k = 0; !err && (k < 3); k++) {
					u[k] -= us / al * a[k];
					ul += u[k] * u[k];
				}
				// 始点は縁の面の上 (軸に垂直) になければならない
				if (!err && (!(ul > 0) || (fabs(us) > 1e-6 * sqrt(al * ul)))) err = 1;
				al = sqrt(al);
				v[0] = ((a[1] * u[2]) - (a[2] * u[1])) / al;
				v[1] = ((a[2] * u[0]) - (a[0] * u[2])) / al;
				v[2] = ((a[0] * u[1]) - (a[1] * u[0])) / al;
				for (int i = 0; !err && (i < nf); i++) {
					APPEND(p->panel, p->npanel, cpanel, panel_t);
					panel_t *e = &p->panel[p->npanel];
					memset(e, 0, sizeof(panel_t));
					e->kind = PANEL_QUAD;
					// 頂点 : (i, 端 1)、(i + 1, 端 1)、(i + 1, 端 2)、(i, 端 2)
					for (int q = 0; q < 4; q++) {
						const int j = (i + (((q == 1) || (q == 2)) ? 1 : 0)) % nf;
						const double w = (q >= 2) ? 1 : 0, r = (q >= 2) ? ratio : 1;
						const double cs = cos(2 * PI * j / nf), sn = sin(2 * PI * j / nf);
						for (int k = 0; k < 3; k++) e->v[(3 * q) + k] = c[k] + (w * a[k]) + (r * ((cs * u[k]) + (sn * v[k])));
					}
					e->thick = num(strkey, token[11], &err);
					e->sigma = num(strkey, token[12], &err);
					e->ndiva = (ntoken >= 16) ? count(strkey, token[15], &err) : 1;
					e->ndivb = count(strkey, token[14], &err);
					e->ndivt = 1;
					if ((e->thick <= 0) || (e->sigma < 0) || (e->ndiva < 1) || (e->ndivb < 1)) err = 1;
					else p->npanel++;
				}
			}
			if (err) {
				printf(errfmt2, "tube");
				return 1;
			}
		}
		else if (!strcmp(strkey, "disk")) {
			// disk = cx cy cz  nx ny nz  半径 厚さ 導電率 nring nsec [分割t]
			// 円板。中心 + nring リング x nsec セクタの極格子で分割する。
			if (ntoken < 13) err = 1;
			else {
				APPEND(p->panel, p->npanel, cpanel, panel_t);
				panel_t *e = &p->panel[p->npanel];
				memset(e, 0, sizeof(panel_t));
				e->kind = PANEL_DISK;
				for (int k = 0; k < 3; k++) {
					e->org[k] = num(strkey, token[2 + k], &err);
					e->nrm[k] = num(strkey, token[5 + k], &err);
				}
				e->radius = num(strkey, token[8], &err);
				e->thick = num(strkey, token[9], &err);
				e->sigma = num(strkey, token[10], &err);
				e->ndiva = count(strkey, token[11], &err);       // nring
				e->ndivb = count(strkey, token[12], &err);       // nsec
				e->ndivt = (ntoken >= 14) ? count(strkey, token[13], &err) : 1;
				if (e->ndivt < 1) err = 1;
				const double nl = sqrt((e->nrm[0] * e->nrm[0])
					+ (e->nrm[1] * e->nrm[1]) + (e->nrm[2] * e->nrm[2]));
				// 中心の双対環は 2 x nsec 頂点なので nsec <= POLY_MAX/2
				if ((nl <= 0) || (e->radius <= 0) || (e->thick <= 0) || (e->sigma < 0)
				 || (e->ndiva < 1) || (e->ndivb < 3) || (e->ndivb > POLY_MAX / 2)) err = 1;
				if (!err) p->npanel++;
			}
			if (err) {
				printf(errfmt2, "disk");
				return 1;
			}
		}
		else if (!strcmp(strkey, "port")) {
			if (ntoken < 5) err = 1;
			else {
				APPEND(p->port, p->nport, cport, port_t);
				port_t *e = &p->port[p->nport];
				e->n1 = nodeid(strkey, token[2], &err);
				e->n2 = nodeid(strkey, token[3], &err);
				e->z0 = num(strkey, token[4], &err);
				if ((e->n1 == e->n2) || !(e->z0 > 0)) err = 1;
				updatemax(p, e->n1);
				updatemax(p, e->n2);
				if (!err) p->nport++;
			}
			if (err) {
				printf(errfmt2, "port");
				return 1;
			}
		}
		else if (!strcmp(strkey, "mixedmode")) {
			// mixedmode = p1 n1 [p2 n2 ...] : 単端ポート番号 (1 始まり) の対
			// (正側, 負側) を差動対にして混合モード S を出す (mixed.csv)。
			// ポート番号の範囲・重複・対内の基準抵抗の一致はポートが
			// 出揃ってから (ファイル末尾で) 検査する
			const int nw = ntoken - 2;
			if ((nw < 2) || ((nw % 2) != 0) || (nw > 2 * MM_MAXPAIR)) err = 1;
			else {
				p->nmm = nw / 2;
				for (int k = 0; k < nw; k++) p->mmport[k] = count(strkey, token[2 + k], &err) - 1;
			}
			if (err) {
				printf(errfmt2, "mixedmode");
				return 1;
			}
		}
		else if (!strcmp(strkey, "frequency")) {
			if (ntoken < 5) err = 1;
			else {
				p->f0 = num(strkey, token[2], &err);
				p->f1 = num(strkey, token[3], &err);
				const int ndiv = inum(strkey, token[4], 0, 10000000, &err);
				p->nfreq = ndiv + 1;
				// 第 4 引数 "log" で等比 (対数) 掃引 (省略時は従来どおり線形)
				p->flog = (ntoken > 5) && !strcmp(token[5], "log");
				if ((ntoken > 6) || ((ntoken > 5) && !p->flog)) err = 1;
				if ((p->f0 <= 0) || (p->f1 < p->f0) || (ndiv < 0)) err = 1;
			}
			if (err) {
				printf(errfmt2, "frequency");
				return 1;
			}
		}
		else if (!strcmp(strkey, "nodetol")) {
			p->nodetol = num(strkey, token[2], &err);
			if (p->nodetol <= 0) {
				printf(errfmt2, "nodetol");
				return 1;
			}
		}
		else if (!strcmp(strkey, "skineffect")) {
			p->skin = inum(strkey, token[2], 0, 1, &err);
		}
		else if (!strcmp(strkey, "capacitance")) {
			p->capacitance = inum(strkey, token[2], 0, 1, &err);
		}
		else if (!strcmp(strkey, "distribution")) {
			p->dist = inum(strkey, token[2], 0, 1, &err);
		}
		else if (!strcmp(strkey, "retardation")) {
			p->retardation = inum(strkey, token[2], 0, 1, &err);
		}
		else if (!strcmp(strkey, "acceleration")) {
			p->accel = inum(strkey, token[2], 0, 1, &err);
		}
		else if (!strcmp(strkey, "transient")) {
			// transient = 1 [帯域端の減衰dB] : 掃引の逆フーリエ変換で時間波形
			p->tran = inum(strkey, token[2], 0, 1, &err);
			if (ntoken >= 4) p->tranatt = num(strkey, token[3], &err);
			if (p->tranatt <= 0) {
				printf(errfmt2, "transient");
				return 1;
			}
		}
		else if (!strcmp(strkey, "planewave")) {
			// planewave = theta phi 偏波 振幅 [位相deg]
			// (theta, phi) は到来方向 (伝搬方向はその逆)、偏波 1 = theta / 2 = phi。
			// 複数行は同時に入射する波 (重ね合わせ、PW_MAX 行まで)。1 行目が
			// leff (pw.csv) と RCS (farpw.csv) の振幅の規格化に使われる
			if ((ntoken < 6) || (p->npw >= PW_MAX)) err = 1;
			else {
				const int k = p->npw;
				p->pwi_th[k] = num(strkey, token[2], &err);
				p->pwi_ph[k] = num(strkey, token[3], &err);
				p->pwi_pol[k] = count(strkey, token[4], &err);
				p->pwi_amp[k] = num(strkey, token[5], &err);
				p->pwi_phase[k] = (ntoken >= 7) ? num(strkey, token[6], &err) : 0;
				if ((p->pwi_pol[k] != 1) && (p->pwi_pol[k] != 2)) err = 1;
				if (p->pwi_amp[k] <= 0) err = 1;
				if (!err) {
					if (k == 0) {
						p->pwth = p->pwi_th[0];
						p->pwph = p->pwi_ph[0];
						p->pwpol = p->pwi_pol[0];
						p->pwamp = p->pwi_amp[0];
						p->pwphase = p->pwi_phase[0];
					}
					p->npw++;
					p->pw = 1;
				}
			}
			if (err) {
				printf(errfmt2, "planewave");
				return 1;
			}
		}
		else if (!strcmp(strkey, "farfield")) {
			if (ntoken < 4) err = 1;
			else {
				p->ffnth = count(strkey, token[2], &err);
				p->ffnph = count(strkey, token[3], &err);
				if ((p->ffnth < 2) || (p->ffnph < 2) || ((p->ffnth + 1.0) * p->ffnph > MAXCELL)) err = 1;
			}
			if (err) {
				printf(errfmt2, "farfield");
				return 1;
			}
		}
		else if (!strcmp(strkey, "nearfield")) {
			// nearfield = x1 y1 z1 x2 y2 z2 n1 n2 n3
			//   角 x1 -> 角 x2 の直方体を各軸 n 分割した格子点 (n = 0 は固定)
			if (ntoken < 11) err = 1;
			else {
				APPEND(p->nf, p->nnf, cnf, nf_t);
				nf_t *e = &p->nf[p->nnf];
				memset(e, 0, sizeof(nf_t));
				for (int k = 0; k < 3; k++) {
					e->p1[k] = num(strkey, token[2 + k], &err);
					e->p2[k] = num(strkey, token[5 + k], &err);
					e->n[k] = count(strkey, token[8 + k], &err);
					if (e->n[k] < 0) err = 1;
				}
				if ((e->n[0] + 1.0) * (e->n[1] + 1.0) * (e->n[2] + 1.0) > MAXCELL) err = 1;
				if (!err) p->nnf++;
			}
			if (err) {
				printf(errfmt2, "nearfield");
				return 1;
			}
		}
		else if (!strcmp(strkey, "grading")) {
			p->grading = inum(strkey, token[2], 0, 1, &err);
		}
		else if (!strcmp(strkey, "corefield")) {
			// corefield = n : 磁性体の中を n 分割の体積要素で走査し、磁束密度と磁気損失を出す
			p->ncf = count(strkey, token[2], &err);
			if ((p->ncf < 1) || (p->ncf > 64)) {
				printf(errfmt2, "corefield");
				return 1;
			}
		}
		else if (!strcmp(strkey, "steinmetz")) {
			// steinmetz = k alpha beta [物体番号] : 損失 k f^alpha B^beta [W/m^3] (SI 単位、B は波高値)
			if ((ntoken < 5) || (ntoken > 6)) err = 1;
			else {
				APPEND(p->stm, p->nstm, cstm, stm_t);
				stm_t *e = &p->stm[p->nstm];
				e->k     = num(strkey, token[2], &err);
				e->alpha = num(strkey, token[3], &err);
				e->beta  = num(strkey, token[4], &err);
				e->body  = (ntoken > 5) ? nodeid(strkey, token[5], &err) : 0;
				if ((e->k <= 0) || (e->alpha <= 0) || (e->beta <= 0) || ((ntoken > 5) && (e->body < 1))) err = 1;
				for (int i = 0; i < p->nstm; i++) {
					if (p->stm[i].body == e->body) err = 1;     // 同じ物体に 2 回
				}
				if (!err) p->nstm++;
			}
			if (err) {
				printf(errfmt2, "steinmetz");
				return 1;
			}
		}
		else if (!strcmp(strkey, "corewave")) {
			// corewave = ポート番号 t1 i1 t2 i2 ... : 芯の損失 (iGSE) の電流の 1 周期の折れ線
			if ((ntoken < 7) || ((ntoken % 2) == 0) || ((ntoken - 3) / 2 > CW_MAX)) err = 1;
			else {
				APPEND(p->cw, p->ncw, ccw, cwave_t);
				cwave_t *e = &p->cw[p->ncw];
				e->port = nodeid(strkey, token[2], &err) - 1;
				e->n    = (ntoken - 3) / 2;
				for (int i = 0; i < e->n; i++) {
					e->t[i] = num(strkey, token[3 + (2 * i)], &err);
					e->i[i] = num(strkey, token[4 + (2 * i)], &err);
					if ((e->t[i] < 0) || (e->t[i] >= 1) || ((i > 0) && (e->t[i] - e->t[i - 1] < 1e-9))) err = 1;
				}
				if (e->t[e->n - 1] - e->t[0] > 1 - 1e-9) err = 1;     // 1 周期後の始点と重なる
				for (int i = 0; i < p->ncw; i++) {
					if (p->cw[i].port == e->port) err = 1;
				}
				if (e->port < 0) err = 1;
				if (!err) p->ncw++;
			}
			if (err) {
				printf(errfmt2, "corewave");
				return 1;
			}
		}
		else if (!strcmp(strkey, "dcloss")) {
			// dcloss = 物体番号 H1 F1 H2 F2 ... : 直流の |H| [A/m] での、steinmetz / corewave の損失の倍率 (0 = 全部の物体。原点 (0, 1) は書かない)
			if ((ntoken < 5) || ((ntoken % 2) == 0) || ((ntoken - 3) / 2 > CW_MAX)) err = 1;
			else {
				APPEND(p->dcl, p->ndcl, cdcl, dcl_t);
				dcl_t *e = &p->dcl[p->ndcl];
				e->body = nodeid(strkey, token[2], &err);
				e->n    = (ntoken - 3) / 2;
				e->h[0] = 0;
				e->f[0] = 1;
				for (int i = 1; i <= e->n; i++) {
					e->h[i] = num(strkey, token[1 + (2 * i)], &err);
					e->f[i] = num(strkey, token[2 + (2 * i)], &err);
					if ((e->h[i] <= e->h[i - 1]) || (e->f[i] <= 0)) err = 1;
				}
				for (int i = 0; i < p->ndcl; i++) {
					if (p->dcl[i].body == e->body) err = 1;     // 同じ物体に 2 回
				}
				if (!err) p->ndcl++;
			}
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "dcbias")) {
			// dcbias = ポート番号 電流[A] : 磁性体の動作点を決める直流
			if (ntoken != 4) err = 1;
			else {
				APPEND(p->dc, p->ndc, cdc, dcb_t);
				dcb_t *e = &p->dc[p->ndc];
				e->port = nodeid(strkey, token[2], &err) - 1;
				e->amp  = num(strkey, token[3], &err);
				if (e->port < 0) err = 1;
				for (int i = 0; i < p->ndc; i++) {
					if (p->dc[i].port == e->port) err = 1;
				}
				if (!err) p->ndc++;
			}
			if (err) {
				printf(errfmt2, "dcbias");
				return 1;
			}
		}
		else if (!strcmp(strkey, "dcsweep")) {
			// dcsweep = ポート番号 I1 I2 分割数 [周波数] : 直流を振った L-I 曲線
			if ((p->dsdiv > 0) || (ntoken < 6) || (ntoken > 7)) err = 1;
			else {
				p->dsport = nodeid(strkey, token[2], &err) - 1;
				p->dsi[0] = num(strkey, token[3], &err);
				p->dsi[1] = num(strkey, token[4], &err);
				p->dsdiv  = count(strkey, token[5], &err);
				if (ntoken > 6) {
					p->dsfreq = num(strkey, token[6], &err);
					if (!(p->dsfreq > 0)) err = 1;
				}
				if ((p->dsi[0] == p->dsi[1]) || (p->dsdiv < 1) || (p->dsdiv > 1000)) err = 1;
			}
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "dcspice")) {
			// dcspice = 0/1 : dcsweep の λ(I) を SPICE のサブサーキットに書く
			p->dcspice = (ntoken == 3) ? nodeid(strkey, token[2], &err) : -1;
			if ((p->dcspice != 0) && (p->dcspice != 1)) err = 1;
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "dcfield")) {
			// dcfield = 0/1 : nearfield の点の直流の B
			p->dcfield = (ntoken == 3) ? nodeid(strkey, token[2], &err) : -1;
			if ((p->dcfield != 0) && (p->dcfield != 1)) err = 1;
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "satcells")) {
			// satcells = n : 場所ごとの飽和。厚さ・軸の方向の層の数
			p->satn = (ntoken == 3) ? count(strkey, token[2], &err) : 0;
			if ((p->satn < 1) || (p->satn > 64)) err = 1;
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "bsat") || !strcmp(strkey, "bhcurve")) {
			// bsat = Bs [物体番号] : 飽和した磁気分極 [T]。bhcurve = 物体番号 H1 B1 H2 B2 ... : 原点を除く B-H 曲線 (A/m、T)
			const int tb = !strcmp(strkey, "bhcurve");
			if (tb ? ((ntoken < 7) || ((ntoken % 2) == 0) || ((ntoken - 3) / 2 > CW_MAX)) : ((ntoken < 3) || (ntoken > 4))) err = 1;
			else {
				APPEND(p->sat, p->nsat, csat, satc_t);
				satc_t *e = &p->sat[p->nsat];
				memset(e, 0, sizeof(satc_t));
				e->body = (tb || (ntoken > 3)) ? nodeid(strkey, token[tb ? 2 : 3], &err) : 0;
				if ((tb || (ntoken > 3)) && (e->body < 1)) err = 1;
				if (tb) e->n = (ntoken - 3) / 2;
				else {
					e->js = num(strkey, token[2], &err);
					if (e->js <= 0) err = 1;
				}
				for (int i = 1; i <= e->n; i++) {
					e->h[i] = num(strkey, token[1 + (2 * i)], &err);
					e->j[i] = num(strkey, token[2 + (2 * i)], &err) - (MU0 * e->h[i]);
				}
				for (int i = 0; i < p->nsat; i++) {
					if (p->sat[i].body == e->body) err = 1;     // 同じ物体に 2 回
				}
				if (!err && tb && sat_setup(e, 0)) {
					printf("%s\n", "*** bhcurve : H must increase and dB/dH must not be smaller than mu0");
					err = 1;
				}
				if (!err) p->nsat++;
			}
			if (err) {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "passivity")) {
			// passivity = 1 : S の最大特異値 (受動性) と max|S - S^T| (相反性) を出す
			p->passchk = inum(strkey, token[2], 0, 1, &err);
			if ((p->passchk != 0) && (p->passchk != 1)) {
				printf(errfmt2, "passivity");
				return 1;
			}
		}
		else if (!strcmp(strkey, "vftran")) {
			// vftran = tstop samples tr [width [tf]] : 有理モデルの時間応答 (width 省略でステップ)
			// vftran = tstop samples tr width tf repeat 周期 : 台形波の繰り返し
			// vftran = tstop samples table ファイル [s|ms|us|ns|ps] [repeat 周期] : 折れ線の波形
			const int tab = (ntoken > 4) && !strcmp(token[4], "table"), rep = (ntoken > 6) && !strcmp(token[ntoken - 2], "repeat");
			int bad = (ntoken < 5);
			free(p->vfwav);
			p->vfwav = NULL;
			p->vfnwav = 0;
			p->vfrep = 0;
			if (rep) {
				p->vfrep = num(strkey, token[ntoken - 1], &err);
				ntoken -= 2;
				bad = !(p->vfrep > 0) || (!tab && (ntoken != 7));
			}
			if (!bad && tab) {
				static const char *const uname[5] = {"s", "ms", "us", "ns", "ps"};
				static const double uval[5] = {1, 1e-3, 1e-6, 1e-9, 1e-12};
				double unit = (ntoken == 6) ? 1 : 0;
				p->vftstop = num(strkey, token[2], &err);
				p->vftran = count(strkey, token[3], &err);
				for (int k = 0; (ntoken == 7) && (k < 5); k++) {
					if (!strcmp(token[6], uname[k])) unit = uval[k];
				}
				bad = !(p->vftstop > 0) || (p->vftran < 1) || (p->vftran > 1000000) || (unit == 0);
				if (!bad) {
					char msg[BUFSIZ];
					if (wave_table_read(p, token[5], unit, msg, sizeof(msg))) {
						printf("*** vftran : %s\n", msg);
						return 1;
					}
				}
			}
			else if (!bad) {
				p->vftstop = num(strkey, token[2], &err);
				p->vftran = count(strkey, token[3], &err);
				p->vftr = num(strkey, token[4], &err);
				p->vftw = (ntoken > 5) ? num(strkey, token[5], &err) : -1;
				p->vftf = (ntoken > 6) ? num(strkey, token[6], &err) : p->vftr;
				bad = !(p->vftstop > 0) || (p->vftran < 1) || (p->vftran > 1000000) || !(p->vftr > 0) ||
					((ntoken > 5) && !(p->vftw >= 0)) || !(p->vftf > 0);
			}
			if (!bad && rep && !tab) {
				// 繰り返す台形波は折れ線として扱う
				const double t[4] = {0, p->vftr, p->vftr + p->vftw, p->vftr + p->vftw + p->vftf};
				p->vfwav = (double *)malloc(8 * sizeof(double));
				if (p->vfwav == NULL) {
					printf("%s\n", "*** memory allocation error (vftran)");
					return 1;
				}
				for (int k = 0; k < 4; k++) {
					if ((k == 2) && !(t[2] > t[1])) continue;
					p->vfwav[2 * p->vfnwav] = t[k];
					p->vfwav[(2 * p->vfnwav) + 1] = ((k == 1) || (k == 2)) ? 1 : 0;
					p->vfnwav++;
				}
			}
			if (!bad && rep) {
				// 1 周期の終わりは始め (0) に戻る。区切りの数 (計算量) にも上限を置く
				const double *w = p->vfwav, *e = &w[2 * (p->vfnwav - 1)];
				if (e[1] != 0) {
					printf("%s\n", "*** vftran : a repeated waveform must end at 0");
					return 1;
				}
				if (e[0] - w[0] > p->vfrep * (1 + 1e-12)) {
					printf("*** vftran : the waveform is longer (%g s) than the repeat period\n", e[0] - w[0]);
					return 1;
				}
				if (p->vftstop / p->vfrep * p->vfnwav > 1e7) {
					printf("%s\n", "*** vftran : too many repeated edges (> 1e7) up to tstop");
					return 1;
				}
			}
			if (bad) {
				printf(errfmt2, "vftran");
				return 1;
			}
		}
		else if (!strcmp(strkey, "vfweight")) {
			// vfweight = 1 : 要素・周波数ごとの重み 1/|H| (相対誤差の最小二乗)、0 : 一様 (既定)
			p->vfweight = inum(strkey, token[2], 0, 1, &err);
			if (strcmp(token[2], "0") && strcmp(token[2], "1")) {
				printf(errfmt2, "vfweight");
				return 1;
			}
		}
		else if (!strcmp(strkey, "vfpassive")) {
			// vfpassive = 1 : vectfit = N S / N Y / N Z のモデルの受動性を検査、2 : 受動化もする
			p->vfpassive = inum(strkey, token[2], 0, 2, &err);
			if ((p->vfpassive < 0) || (p->vfpassive > 2)) {
				printf(errfmt2, "vfpassive");
				return 1;
			}
		}
		else if (!strcmp(strkey, "vfspice")) {
			// vfspice = 1 : vectfit = N Y の有理モデルを R / L / C のサブサーキットに書く
			p->vfspice = inum(strkey, token[2], 0, 1, &err);
			if ((p->vfspice != 0) && (p->vfspice != 1)) {
				printf(errfmt2, "vfspice");
				return 1;
			}
		}
		else if (!strcmp(strkey, "vectfit")) {
			// vectfit = npoles [S|Y|Z|V] [iterations] : 掃引した S / Y / Z、または平面波の
			// 誘起端子電圧 V を共通の極の有理関数に当てはめる (vfit.csv)
			p->vfnp = count(strkey, token[2], &err);
			p->vfpar = 'S';
			p->vfiter = 10;
			int bad = (p->vfnp < 1) || (p->vfnp > VF_MAXPOLE);
			if (ntoken >= 4) {
				const char c = (char)toupper((unsigned char)token[3][0]);
				if (((c != 'S') && (c != 'Y') && (c != 'Z') && (c != 'V')) || (token[3][1] != '\0')) bad = 1;
				p->vfpar = c;
			}
			if (ntoken >= 5) {
				p->vfiter = count(strkey, token[4], &err);
				if ((p->vfiter < 1) || (p->vfiter > 1000)) bad = 1;
			}
			if (bad) {
				printf(errfmt2, "vectfit");
				return 1;
			}
		}
		else if (!strcmp(strkey, "touchstone")) {
			// touchstone = 1 (peec.sNp のみ、既定) | 2 (Touchstone 2.0 の peec.ts も書く)
			p->tsver = inum(strkey, token[2], 1, 2, &err);
			if ((p->tsver != 1) && (p->tsver != 2)) {
				printf(errfmt2, "touchstone");
				return 1;
			}
		}
		else if (!strcmp(strkey, "spice")) {
			// spice = 1 [kmin [分割数]] : 準静的な等価回路を peec.cir に書く (|k| <= kmin の結合は省く。
			// 分割数は損失のある線路の区間の数)
			p->spice = inum(strkey, token[2], 0, 1, &err);
			p->spkmin = (ntoken >= 4) ? num(strkey, token[3], &err) : 0;
			p->spsect = (ntoken >= 5) ? count(strkey, token[4], &err) : 0;
			if (((p->spice != 0) && (p->spice != 1)) || (p->spkmin < 0) || (p->spkmin >= 1) ||
			    ((ntoken >= 5) && ((p->spsect < 1) || (p->spsect > 1000)))) {
				printf(errfmt2, "spice");
				return 1;
			}
		}
		else if (!strcmp(strkey, "basis")) {
			// basis = 0 (区間ごとに一定の電流、既定) | 1 (区分線形の電流、細線のみ)
			p->basis = inum(strkey, token[2], 0, 1, &err);
			if ((p->basis != 0) && (p->basis != 1)) {
				printf(errfmt2, "basis");
				return 1;
			}
		}
		else if (!strcmp(strkey, "compression")) {
			// compression = 1 [tol] : 部分インダクタンスを H 行列で圧縮
			p->compress = inum(strkey, token[2], 0, 1, &err);
			if (ntoken >= 4) p->ctol = num(strkey, token[3], &err);
			if (p->ctol <= 0) {
				printf(errfmt2, "compression");
				return 1;
			}
		}
		else if (!strcmp(strkey, "groundplane")) {
			// groundplane = z0            (z = z0 の面 : 従来の書き方)
			// groundplane = x|y|z c       (軸に垂直な面。互いに直交する 3 枚まで)
			// groundplane = normal nx ny nz d   (斜めの面 n・r = d、導体は n・r >= d の側)
			if (!strcmp(token[2], "normal")) {
				const double nx = (ntoken == 7) ? num(strkey, token[3], &err) : 0, ny = (ntoken == 7) ? num(strkey, token[4], &err) : 0, nz = (ntoken == 7) ? num(strkey, token[5], &err) : 0;
				const double r = sqrt((nx * nx) + (ny * ny) + (nz * nz));
				if (!(r > 0) || (p->ngo >= 3)) {
					printf(errfmt2, "groundplane");
					return 1;
				}
				p->gon[p->ngo][0] = nx / r;
				p->gon[p->ngo][1] = ny / r;
				p->gon[p->ngo][2] = nz / r;
				p->gon[p->ngo][3] = num(strkey, token[6], &err) / r;
				if (err) {
					printf(errfmt2, "groundplane");
					return 1;
				}
				p->ngo++;
				p->gp = 1;
				continue;
			}
			int ax = 2;
			double c;
			if (!strcmp(token[2], "x") || !strcmp(token[2], "y") || !strcmp(token[2], "z")) {
				ax = token[2][0] - 'x';
				if (ntoken < 4) err = 1;
				c = (ntoken >= 4) ? num(strkey, token[3], &err) : 0;
			}
			else {
				c = num(strkey, token[2], &err);
			}
			// 同じ軸の 2 枚目は平行な 2 面 (1 組だけ)。小さい方を gpc、間隔を gpd に入れる
			int pair = -1;
			for (int k = 0; k < p->ngp; k++) {
				if (p->gpax[k] == ax) pair = k;
			}
			if (pair >= 0) {
				if (err || (p->gppair >= 0) || (c == p->gpc[pair])) err = 1;
				else {
					p->gppair = pair;
					p->gpd = fabs(c - p->gpc[pair]);
					if (c < p->gpc[pair]) p->gpc[pair] = c;
					continue;
				}
			}
			if (p->ngp >= 3) err = 1;
			if (err) {
				printf(errfmt2, "groundplane");
				return 1;
			}
			p->gpax[p->ngp] = ax;
			p->gpc[p->ngp] = c;
			p->ngp++;
			p->gp = 1;
		}
		else if (!strcmp(strkey, "gmin")) {
			p->gmin = num(strkey, token[2], &err);
			if (p->gmin < 0) {
				printf(errfmt2, "gmin");
				return 1;
			}
		}
		else {
			// 未知キーは無視する (前方互換)
			err = 0;
			fprintf(fp_log, "note : unknown key '%s' is ignored\n", strkey);
		}
		// ここまで残った誤り (数でない語など。err を自分で調べない分岐の分)
		if (err) {
			printf(errfmt2, strkey);
			return 1;
		}

		nline++;
	}

	// mutual の名前を inductor index に解決
	for (int i = 0; i < p->nmut; i++) {
		mut_t *e = &p->mut[i];
		int n1 = 0, n2 = 0;
		for (int j = 0; j < p->nind; j++) {
			if (!strcmp(e->name1, p->ind[j].name)) {
				e->l1 = j;
				n1++;
			}
			if (!strcmp(e->name2, p->ind[j].name)) {
				e->l2 = j;
				n2++;
			}
		}
		if ((n1 > 1) || (n2 > 1)) {
			printf("*** mutual : more than one inductor is named %s\n", (n1 > 1) ? e->name1 : e->name2);
			return 1;
		}
		if ((e->l1 < 0) || (e->l2 < 0) || (e->l1 == e->l2)) {
			printf("*** mutual : unknown or same inductor : %s %s\n", e->name1, e->name2);
			return 1;
		}
	}

	if ((p->nmut > 0) && (mutual_repeated(p) || mutual_indefinite(p))) return 1;

	// 必須キーの確認
	if (p->nport <= 0) {
		printf("%s\n", "*** no port data");
		return 1;
	}
	if (p->nfreq <= 0) {
		printf("%s\n", "*** no frequency data");
		return 1;
	}
	// mixedmode : 各ポートは 1 つの対にしか入れない。差動 / 同相の基準
	// (2 z0 / z0/2) は対の 2 ポートの z0 が等しいときだけ定義できる
	for (int k = 0; k < 2 * p->nmm; k++) {
		const int ip = p->mmport[k];
		int bad = (ip < 0) || (ip >= p->nport);
		for (int l = 0; !bad && (l < k); l++) {
			if (p->mmport[l] == ip) bad = 1;
		}
		if (!bad && ((k % 2) == 1) && (p->port[ip].z0 != p->port[p->mmport[k - 1]].z0)) {
			printf("*** mixedmode : ports %d and %d must have the same reference impedance\n",
				p->mmport[k - 1] + 1, ip + 1);
			return 1;
		}
		if (bad) {
			printf("*** mixedmode : invalid or duplicated port number %d\n", ip + 1);
			return 1;
		}
	}
	// excitation : 範囲外・重複のポートは拒否 (重ね合わせの重みが曖昧になる)
	for (int k = 0; k < p->nexc; k++) {
		int bad = (p->exc[k].port >= p->nport);
		for (int l = 0; !bad && (l < k); l++) {
			if (p->exc[l].port == p->exc[k].port) bad = 1;
		}
		if (bad) {
			printf("*** excitation : invalid or duplicated port number %d\n", p->exc[k].port + 1);
			return 1;
		}
	}
	if ((p->nres + p->ncap + p->nind + p->ntl + p->nml + p->nsb + p->nwire + p->nplate + p->npanel) <= 0) {
		printf("%s\n", "*** no element data (resistor/capacitor/inductor/tline/mtl/sparam/wire/bar/plate/polygon/disk)");
		return 1;
	}
	for (int b = 0; b < p->nml; b++) {
		const char *msg = mtl_check(&p->ml[b]);
		if (msg != NULL) {
			printf("*** mtl #%d : %s\n", b + 1, msg);
			return 1;
		}
	}
	// sparam : 掃引の全周波数がファイルの範囲内であること (外挿しない)
	for (int b = 0; b < p->nsb; b++) {
		for (int k = 0; k < p->nfreq; k++) {
			const double f = freq_at(p, k);
			if (!sp_covers(&p->sb[b], f)) {
				printf("*** sparam : %g Hz is outside the frequency range of %s (%g - %g Hz)\n",
					f, p->sb[b].fn, p->sb[b].freq[0], p->sb[b].freq[p->sb[b].nf - 1]);
				return 1;
			}
		}
	}
	// vectfit : 未知数の数 (要素ごとに極 + d + e と共有の σ) より周波数点が多いこと
	if ((p->vfnp > 0) && (p->nfreq < p->vfnp + 2)) {
		printf("*** vectfit : %d poles need at least %d frequencies (have %d)\n",
			p->vfnp, p->vfnp + 2, p->nfreq);
		return 1;
	}
	if ((p->vfnp > 0) && (p->vfpar == 'V')) {
		if (!p->pw) {
			printf("%s\n", "*** vectfit = npoles V requires planewave");
			return 1;
		}
		// 時間波形が実数になるのは V(-w) = V(w)* のときだけ : 一定の位相は表せない
		for (int k = 0; k < p->npw; k++) {
			if (fabs(sin(p->pwi_phase[k] * PI / 180)) > 1e-12) {
				printf("%s\n", "*** vectfit = npoles V requires planewave phases of 0 or 180 deg");
				return 1;
			}
		}
	}
	if (p->ncf && ((p->nmbody <= 0) || (p->nport <= 0))) {
		printf("%s\n", "*** corefield requires mball / mrod / mprism and a port");
		return 1;
	}
	if (p->nstm && !p->ncf) {
		printf("%s\n", "*** steinmetz requires corefield");
		return 1;
	}
	if (p->ncw && !p->nstm) {
		printf("%s\n", "*** corewave requires steinmetz");
		return 1;
	}
	if (p->ndcl && (!p->nstm || (p->ndc <= 0))) {
		printf("%s\n", "*** dcloss requires steinmetz and dcbias");
		return 1;
	}
	for (int i = 0; i < p->ndcl; i++) {
		if (p->dcl[i].body > p->nmbody) {
			printf("*** dcloss : body %d does not exist (%d magnetic bodies)\n", p->dcl[i].body, p->nmbody);
			return 1;
		}
	}
	for (int i = 0; i < p->ncw; i++) {
		if (p->cw[i].port >= p->nport) {
			printf("*** corewave : port %d does not exist (%d ports)\n", p->cw[i].port + 1, p->nport);
			return 1;
		}
	}
	for (int i = 0; i < p->nstm; i++) {
		if (p->stm[i].body > p->nmbody) {
			printf("*** steinmetz : body %d does not exist (%d magnetic bodies)\n", p->stm[i].body, p->nmbody);
			return 1;
		}
	}
	if (p->vftran && (p->vfnp <= 0)) {
		printf("%s\n", "*** vftran requires vectfit");
		return 1;
	}
	if (p->vfweight && (p->vfnp <= 0)) {
		printf("%s\n", "*** vfweight requires vectfit");
		return 1;
	}
	if (p->vfpassive && ((p->vfnp <= 0) || (p->vfpar == 'V'))) {
		printf("%s\n", "*** vfpassive requires vectfit = npoles S, Y or Z");
		return 1;
	}
	// vfspice : 端子間の枝に分けられるのは Y だけ。サブサーキットの基準端子は 1 個なので、
	// 多ポートでは全ポートの負側の節点が共通であること
	if (p->vfspice) {
		if ((p->vfnp <= 0) || (p->vfpar != 'Y')) {
			printf("%s\n", "*** vfspice = 1 requires vectfit = npoles Y");
			return 1;
		}
		for (int i = 1; i < p->nport; i++) {
			if (p->port[i].n2 != p->port[0].n2) {
				printf("*** vfspice : ports 1 and %d must share the negative node\n", i + 1);
				return 1;
			}
		}
	}
	// 誘電体は電位係数 (束縛電荷) が無いと意味を持たない
	if ((p->ndiel > 0) && !p->capacitance) {
		printf("%s\n", "*** dielectric requires capacitance = 1");
		return 1;
	}
	// 曲面の誘電体は束縛電荷だけの準静的な扱い (dsurf.c)
	if (p->ndbody > 0) {
		const char *why = NULL;
		if (!p->capacitance) why = "capacitance = 1";
		else if (p->retardation) why = "retardation = 0 (use dielectric bricks for full wave)";
		else if (p->spice && dsurf_lossy(p)) why = "lossless non-dispersive dielectric with spice = 1";
		if (why != NULL) {
			printf("*** dball / drod requires %s\n", why);
			return 1;
		}
	}
	for (int b = 0; b < p->nmbody; b++) {
		const char *why = (p->mbody[b].kind == DBODY_PRISM) ? prism_check(&p->mbody[b]) : NULL;
		if (why == NULL) continue;
		printf("*** mprism (body #%d) : %s\n", b + 1, why);
		return 1;
	}
	for (int b = 0, n = p->nmbody; b < n; b++) {
		dbody_t *e = &p->mbody[b];
		if (b == 0) p->nmbody = 0;
		// μr = 1 で損失も無ければ空気と同じ
		if ((e->kind == DBODY_PRISM) && (e->mat.epsr - 1 <= 1e-8) && (e->mat.tand <= 1e-8)) {
			free(e->tab);
			free(e->poly);
			e->tab = e->poly = NULL;
			continue;
		}
		const dbody_t t = *e;
		if (b != p->nmbody) e->tab = e->poly = NULL;
		p->mbody[p->nmbody++] = t;
	}
	// 磁性体 (msurf.c) は準静的な密行列の Lp に足すだけなので、検証した組み合わせ以外は断る
	if ((p->ndc > 0) != (p->nsat > 0)) {
		printf("%s\n", (p->ndc > 0) ? "*** dcbias requires bsat or bhcurve" : "*** bsat / bhcurve requires dcbias");
		return 1;
	}
	if (p->dsdiv > 0) {
		int k = 0;
		while ((k < p->ndc) && (p->dc[k].port != p->dsport)) k++;
		if (k >= p->ndc) {
			printf("*** dcsweep requires dcbias for port %d\n", p->dsport + 1);
			return 1;
		}
	}
	if (p->dcspice && (p->dsdiv <= 0)) {
		printf("%s\n", "*** dcspice requires dcsweep");
		return 1;
	}
	for (int k = 0; p->dcspice && (k < p->ndc); k++) {
		// 電流 0 を磁束の基準にする。ほかの巻線の直流があると λ は奇関数でなく、符号の逆の側を作れない
		if ((p->dc[k].port != p->dsport) && (p->dc[k].amp != 0) && (p->dsi[0] * p->dsi[1] > 0)) {
			printf("%s\n", "*** dcspice : the range of dcsweep must include 0 A when another port has a DC current");
			return 1;
		}
	}
	if (p->dcfield && ((p->ndc <= 0) || (p->nnf <= 0))) {
		printf("%s\n", "*** dcfield requires dcbias and nearfield");
		return 1;
	}
	if ((p->satn > 0) && (p->ndc <= 0)) {
		printf("%s\n", "*** satcells requires dcbias");
		return 1;
	}
	if (p->ndc > 0) {
		if (p->nmbody <= 0) {
			printf("%s\n", "*** dcbias requires mball / mrod / mprism with mu_r > 1");
			return 1;
		}
		if (p->nsb > 0) {
			printf("%s\n", "*** dcbias cannot be used with sparam (no DC data)");
			return 1;
		}
		for (int i = 0; i < p->ndc; i++) {
			if (p->dc[i].port >= p->nport) {
				printf("*** dcbias : port %d does not exist (%d ports)\n", p->dc[i].port + 1, p->nport);
				return 1;
			}
		}
		int all = -1;
		for (int i = 0; i < p->nsat; i++) {
			if (p->sat[i].body == 0) all = i;
			if (p->sat[i].body > p->nmbody) {
				printf("*** bsat / bhcurve : body %d does not exist (%d magnetic bodies)\n", p->sat[i].body, p->nmbody);
				return 1;
			}
		}
		// 物体を指定しない bsat は、指定の無い残りの物体に配る
		if (all >= 0) {
			const satc_t e = p->sat[all];
			p->sat[all] = p->sat[--p->nsat];
			for (int b = 1; b <= p->nmbody; b++) {
				int k = 0;
				while ((k < p->nsat) && (p->sat[k].body != b)) k++;
				if (k < p->nsat) continue;
				APPEND(p->sat, p->nsat, csat, satc_t);
				p->sat[p->nsat] = e;
				p->sat[p->nsat++].body = b;
			}
		}
		for (int i = 0; i < p->nsat; i++) {
			if ((p->sat[i].n <= 0) && sat_setup(&p->sat[i], msurf_mu0(&p->mbody[p->sat[i].body - 1]))) {
				printf("*** bsat : body %d needs mu_r > 1\n", p->sat[i].body);
				return 1;
			}
		}
	}
	if (p->nmbody > 0) {
		const char *why = NULL;
		if (p->retardation) why = "retardation = 0";
		else if (p->compress) why = "compression = 0";
		else if (p->basis) why = "basis = 0";
		else if ((p->nwire + p->nplate + p->npanel) <= 0) why = "conductor geometry (wire/bar/plate/quad/disk)";
		for (int b = 0; (why == NULL) && p->spice && (b < p->nmbody); b++) {
			if ((p->mbody[b].mat.tand > 0) || (p->mbody[b].mat.npole > 0) || (p->mbody[b].nt > 0)) why = "tan(delta) = 0 and no dispersion with spice = 1";
		}
		if (why != NULL) {
			printf("*** mball / mrod / mprism requires %s\n", why);
			return 1;
		}
		// 透磁率の表は外挿しない (端の丸めは許す)
		for (int b = 0; b < p->nmbody; b++) {
			const dbody_t *e = &p->mbody[b];
			for (int k = 0; (e->nt > 0) && (k <= p->nfreq); k++) {
				// 最後は dcsweep の周波数
				const double f = (k < p->nfreq) ? freq_at(p, k) : ((p->dsfreq > 0) ? p->dsfreq : freq_at(p, 0));
				if ((f >= e->tab[0] * (1 - 1e-9)) && (f <= e->tab[3 * (e->nt - 1)] * (1 + 1e-9))) continue;
				printf("*** mball / mrod / mprism #%d : %g Hz is outside the permeability table (%g - %g Hz)\n", b + 1, f, e->tab[0], e->tab[3 * (e->nt - 1)]);
				return 1;
			}
		}
	}
	// acceleration は密 LU の再利用が前提なので圧縮とは併用できない
	if (p->compress && p->accel) {
		printf("%s\n", "*** compression = 1 and acceleration = 1 are mutually exclusive");
		return 1;
	}
	if (p->compress && ((p->nwire + p->nplate + p->npanel) <= 0)) {
		printf("%s\n", "*** compression = 1 requires conductor geometry (wire/bar/plate/quad/disk)");
		return 1;
	}
	if (p->ngo > 0) {
		const char *why = gp_group(p);
		if (why != NULL) {
			printf("*** groundplane : %s\n", why);
			return 1;
		}
	}
	// 平行な 2 面 : 外へは放射せず、外からの平面波も入らない (垂直なセルは遅延ありのときだけ。wire.c)
	if (p->gppair >= 0) {
		const char *why = NULL;
		if (p->retardation && p->basis) why = "basis = 0 with retardation = 1";
		else if (p->ffnth > 0) why = "no farfield (nothing radiates out of the plates)";
		else if (p->npw > 0) why = "no planewave (the plates shield it)";
		if (why != NULL) {
			printf("*** groundplane : two parallel planes require %s\n", why);
			return 1;
		}
	}
	// spice = 1 は準静的な R / L / C で書ける構成だけ : 密な Lp / C が要る (圧縮不可)、
	// basis = 1 の傾斜関数・分散の無い tanδ (因果的でない) は書けない。線路は spice_lines()
	if (p->spice) {
		const char *why = NULL;
		if (p->compress) why = "compression = 0";
		else if (p->basis) why = "basis = 0";
		for (int i = 0; (why == NULL) && (i < p->ndiel); i++) {
			if ((p->diel[i].tand != 0) && (p->diel[i].npole <= 0)) why = "causal dielectric loss (poles or sigma instead of tan(delta))";
		}
		if (why == NULL) why = spice_lines(p);
		if ((why == NULL) && (p->nsb > 0)) why = "no sparam (S-parameter blocks have no SPICE equivalent here)";
		if (why != NULL) {
			printf("*** spice = 1 requires %s\n", why);
			return 1;
		}
	}
	// basis = 1 は細線 (分割しない wire / bar) の電荷で駆動する傾斜関数なので、
	// 容量性 PEEC が必須。面導体・体積セル・誘電体・圧縮は扱わない
	if (p->basis) {
		const char *why = NULL;
		if (!p->capacitance) why = "capacitance = 1";
		else if (p->nwire <= 0) why = "wire or bar conductors";
		else if ((p->nplate + p->npanel) > 0) why = "thin wires only (no plate/quad/disk)";
		else if (p->ndiel > 0) why = "no dielectric";
		else if (p->compress) why = "compression = 0";
		for (int i = 0; (why == NULL) && (i < p->nwire); i++) {
			if ((p->wire[i].ndivw > 1) || (p->wire[i].ndivt > 1)) why = "no cross-section subdivision";
		}
		if (why != NULL) {
			printf("*** basis = 1 requires %s\n", why);
			return 1;
		}
	}

	return 0;
}


// peec_t が抱える動的配列をまとめて解放する
//
// 確保箇所はファイルをまたぐ (input_data / wire_build / lp_fill / pot_fill /
// mna_numbering / solve) が、いずれも peec_t のメンバとして最後まで保持される
// ので解放も 1 箇所にまとめる。input_data() 冒頭の memset で全ポインタが NULL
// から始まるため、途中で失敗した状態から呼んでも安全 (free(NULL) は無害)。
//
// バッチ実行ではプロセス終了時にまとめて回収されるが、密行列 (lp / cmat) が
// 支配的で規模に比例して増えるため、LeakSanitizer を CI に掛けられるように
// 明示的に解放する。
void peec_free(peec_t *p)
{
	if (p == NULL) return;

	// ネットリスト (input_data.c)
	free(p->plate);
	free(p->panel);
	free(p->diel);
	free(p->dbody);
	dsurf_free(p->dsf);
	for (int b = 0; b < p->nmbody; b++) {
		free(p->mbody[b].tab);
		free(p->mbody[b].poly);
	}
	free(p->vfwav);
	free(p->mbody);
	free(p->msx);
	free(p->msxpw);
	msurf_free(p->msf);
	free(p->res);
	free(p->cap);
	free(p->ind);
	free(p->mut);
	free(p->src);
	free(p->tl);
	for (int b = 0; b < p->nsb; b++) {
		sp_free(&p->sb[b]);
	}
	free(p->sb);
	for (int b = 0; b < p->nml; b++) {
		mtl_free(&p->ml[b]);
	}
	free(p->ml);
	free(p->exc);
	free(p->stm);
	free(p->cw);
	free(p->dcl);
	free(p->dc);
	free(p->sat);
	satv_free(p->vsf);
	free(p->port);
	free(p->wire);
	free(p->helix);
	free(p->ncid);
	free(p->ncxyz);
	free(p->nf);

	// 形状・分割 (wire.c)
	free(p->seg);
	free(p->chg);
	free(p->chgnode);
	free(p->gid);
	free(p->guse);
	free(p->gxyz);

	// 部分要素 (partial.c / potential.c / hmatrix.c)
	hmat_free(p->hlp);
	free(p->lp);
	free(p->cellid);
	free(p->cellof);
	free(p->carea);
	free(p->csoff);
	free(p->csidx);
	free(p->cpt);
	free(p->cmat);
	free(p->bk);
	free(p->bx);

	// MNA と結果 (mna.c / solve.c)
	free(p->nodemap);
	free(p->zin);
	free(p->zmat);
	free(p->smat);
	free(p->segi);
	free(p->cellq);
	free(p->voc);
	free(p->segipw);
	free(p->cellqpw);

	memset(p, 0, sizeof(peec_t));
}
