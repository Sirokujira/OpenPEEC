/*
sparam.c — Touchstone ファイルの S / Y / Z / H / G パラメータを N ポートの回路素子にする (sparam)

  sparam = ファイル n1+ n1- [n2+ n2- ...]

測定・別ツールの S パラメータ (1.1 の .sNp、2.0 の [Version] 2.0 形式) を読み、
ポート i の端子対 (n_i+, n_i-) の間に置く。ポート電流 I_i (n_i+ から素子へ
流れ込む向き) を未知数に足し、実の基準抵抗 Zr_i の電力波
  a_i = (V_i + Zr_i I_i)/(2 sqrt(Zr_i))、b_i = (V_i - Zr_i I_i)/(2 sqrt(Zr_i))
の関係 b = S a を 1 ポート 1 行で組む (mna.c) :

  V_i - Zr_i I_i - Σ_j S_ij sqrt(Zr_i/Zr_j) (V_j + Zr_j I_j) = 0

tline の進行波の形 (不変条件 21) を一般の S 行列にしたもので、Z / Y 行列を
経由しないので S が 1 を固有値に持つ (Z が存在しない) 開放・短絡でも特異に
ならない。Y / Z のファイルはそのまま
  Z : V_i - Σ_j Z_ij I_j = 0、  Y : Σ_j Y_ij V_j - I_i = 0
を組む (1.1 は R で規格化された値なので Z = z R、Y = y/R、2.0 は規格化しない)。
2 ポートの H / G は [V1 I2] = H [I1 V2]、[I1 V2] = G [V1 I2] をそのまま組む
(1.1 の規格化は h11 R、h22/R、g11/R、g22 R、非対角は無次元)。

混合モード (2.0 の [Mixed-Mode Order]) は読み込むときに単端へ戻す。対 (p, q) で
  V_D = V_p - V_q、I_D = (I_p - I_q)/2、V_C = (V_p + V_q)/2、I_C = I_p + I_q
([V] = A V、[I] = B I、B = A^-T) なので Z = B^T Zmm B、Y = A^T Ymm A。S は基準抵抗が対の 2 ポートで
等しい (差動 2 R、同相 R/2) ときの直交行列 M (D = (p - q)/√2、C = (p + q)/√2) で S = M^T Smm M。
掃引周波数での値はファイルの隣接 2 点の実部・虚部の線形補間で、
ファイルの範囲外の周波数は入力検査で拒否する (外挿しない)。

対応する書式 :
  オプション行 "# [Hz|kHz|MHz|GHz] [S|Y|Z|H|G] [DB|MA|RI] [R 基準抵抗]" (既定 GHz S MA R 50)。
  H / G は 2 ポートだけ。'!' 以降は注釈。
  1.1 : ポート数は sparam の端子対の数。拡張子 .sNp があれば N と一致すること。
        2 ポートは 11 21 12 22 の列順、それ以外は行優先。2 ポートで周波数が
        戻ったらそこから先は雑音パラメータとして読み飛ばす。
  2.0 : [Version] 2.0 (2.x)、[Number of Ports] (端子対の数と一致)、
        [Two-Port Data Order] 12_21 | 21_12 (2 ポートで必須)、
        [Number of Frequencies]、[Reference] (ポートごとの基準抵抗、複数行可)、
        [Matrix Format] Full | Lower | Upper (三角は対称に埋める)、
        [Mixed-Mode Order] Dp,q Cp,q Sn ... (S / Y / Z。行・列の並び。p, q は単端のポート番号で、
        [Reference] は単端のポート順)、[Network Data] ... [Noise Data] / [End]。
        [Begin Information] ... [End Information] は読み飛ばす。
*/

#include "peec.h"
#include <ctype.h>

// 大文字小文字を無視した比較
static int ieq(const char *a, const char *b)
{
	while (*a && *b) {
		if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
		a++;
		b++;
	}
	return (*a == '\0') && (*b == '\0');
}

// 先頭が keyword (大文字小文字無視) なら 1
static int ihead(const char *s, const char *kw)
{
	while (*kw) {
		if (tolower((unsigned char)*s) != tolower((unsigned char)*kw)) return 0;
		s++;
		kw++;
	}
	return 1;
}

// ファイル全体を読み込む (行長の上限を持たないため)
static char *slurp(const char *fn, size_t *len)
{
	FILE *fp = fopen(fn, "rb");
	if (fp == NULL) return NULL;
	size_t cap = 65536, n = 0;
	char *buf = (char *)malloc(cap + 1);
	for (;;) {
		if (n == cap) {
			cap *= 2;
			buf = (char *)realloc(buf, cap + 1);
		}
		const size_t got = fread(buf + n, 1, cap - n, fp);
		if (got == 0) break;
		n += got;
	}
	fclose(fp);
	buf[n] = '\0';
	*len = n;
	return buf;
}

// 文字列中の数値を順に v[] に足す (数値でない語があれば 1)
static int scan_numbers(char *s, double **v, int *nv, int *cv)
{
	char *p = s;
	for (;;) {
		while (*p && isspace((unsigned char)*p)) p++;
		if (*p == '\0') break;
		char *endp = NULL;
		const double x = strtod(p, &endp);
		if ((endp == p) || (*endp && !isspace((unsigned char)*endp)) || !isfinite(x)) return 1;
		if (*nv >= *cv) {
			*cv = *cv ? (2 * *cv) : 1024;
			*v = (double *)realloc(*v, (size_t)*cv * sizeof(double));
		}
		(*v)[(*nv)++] = x;
		p = endp;
	}
	return 0;
}

// キーワードの引数が 1 個の非負整数でなければ 1
static int arg_int(char *arg, int *v)
{
	char *tok[2];
	return (tokenize(arg, " \t", tok, 2) != 1) || !str_int(tok[0], v) || (*v < 0);
}

// ファイル名の拡張子 .sNp / .yNp / .zNp / .hNp / .gNp の N (無ければ 0)
static int ext_ports(const char *fn)
{
	const char *dot = strrchr(fn, '.');
	if (dot == NULL) return 0;
	const int c = tolower((unsigned char)dot[1]);
	if ((c != 's') && (c != 'y') && (c != 'z') && (c != 'h') && (c != 'g')) return 0;
	const char *q = dot + 2;
	int n = 0, nd = 0;
	while (isdigit((unsigned char)*q) && (nd < 9)) {
		n = (10 * n) + (*q - '0');
		q++;
		nd++;
	}
	if ((nd == 0) || (tolower((unsigned char)q[0]) != 'p') || (q[1] != '\0')) return 0;
	return n;
}

// [Mixed-Mode Order] の引数 (Dp,q / Cp,q / Sn を np 個) -> 種類 'D' 'C' 'S' と 0 始まりのポート番号。
// どの対にも D と C が 1 個ずつあり、全ポートが 1 回ずつ現れること。間違いは 1
static int mixed_order(char *arg, int np, char *mk, int *mp, int *mq)
{
	char **tok = (char **)malloc((size_t)(np + 1) * sizeof(char *));
	int *use = (int *)calloc((size_t)np, sizeof(int));     // S = 3、D = 1、C = 2 の和が全ポートで 3
	int bad = (tokenize(arg, " \t", tok, np + 1) != np);
	for (int i = 0; !bad && (i < np); i++) {
		const int c = toupper((unsigned char)tok[i][0]);
		char *e = NULL;
		const long p = strtol(tok[i] + 1, &e, 10);
		long q = p;
		if ((c == 'D') || (c == 'C')) {
			if (*e != ',') bad = 1;
			else q = strtol(e + 1, &e, 10);
			if (p == q) bad = 1;
		}
		else if (c != 'S') bad = 1;
		if ((*e != '\0') || (p < 1) || (p > np) || (q < 1) || (q > np)) bad = 1;
		if (bad) break;
		mk[i] = (char)c;
		mp[i] = (int)p - 1;
		mq[i] = (int)q - 1;
		const int u = (c == 'S') ? 3 : ((c == 'D') ? 1 : 2);
		if (use[p - 1] & u) bad = 1;
		use[p - 1] |= u;
		if (c != 'S') {
			if (use[q - 1] & u) bad = 1;
			use[q - 1] |= u;
		}
	}
	for (int i = 0; !bad && (i < np); i++) {
		if (use[i] != 3) bad = 1;
		// D と C は同じ対を指すこと
		for (int j = 0; j < np; j++) {
			if ((mk[i] == 'D') && (mk[j] == 'C') &&
			    ((mp[j] == mp[i]) || (mq[j] == mp[i]) || (mp[j] == mq[i]) || (mq[j] == mq[i])) &&
			    ((mp[i] + mq[i] != mp[j] + mq[j]) || ((mp[j] != mp[i]) && (mp[j] != mq[i])))) bad = 1;
		}
	}
	free(tok);
	free(use);
	return bad;
}

// 混合モードの行列 a [np x np] を単端へ : a <- T^T a T (行 i の T は p 列に tp、q 列に tq)
static void mixed_to_single(int np, int ptype, const char *mk, const int *mp, const int *mq, d_complex_t *a, d_complex_t *w)
{
	for (int m = 0; m < np * np; m++) w[m] = d_complex(0, 0);
	for (int i = 0; i < np; i++) {
		for (int j = 0; j < np; j++) {
			double t[2][2];
			int id[2][2];
			for (int s = 0; s < 2; s++) {
				const int r = s ? j : i, dm = (mk[r] == 'D');
				// S : 1/√2、Z : I の変換 (D 1/2、C 1)、Y : V の変換 (D 1、C 1/2)
				const double u = (ptype == 0) ? sqrt(0.5) : (((ptype == 2) == dm) ? 0.5 : 1);
				id[s][0] = mp[r];
				id[s][1] = mq[r];
				t[s][0] = (mk[r] == 'S') ? 1 : u;
				t[s][1] = (mk[r] == 'S') ? 0 : (dm ? -u : u);
			}
			for (int x = 0; x < 2; x++) {
				for (int y = 0; y < 2; y++) {
					d_complex_t *d = &w[(id[0][x] * np) + id[1][y]];
					*d = d_add(*d, d_rmul(t[0][x] * t[1][y], a[(i * np) + j]));
				}
			}
		}
	}
	memcpy(a, w, (size_t)np * np * sizeof(d_complex_t));
}

int sp_read(sblock_t *b, char *msg, size_t nmsg)
{
	const int np = b->np;
	size_t len = 0;
	char *buf = slurp(b->fn, &len);
	if (buf == NULL) {
		snprintf(msg, nmsg, "cannot open %s", b->fn);
		return 1;
	}

	double unit = 1e9, rdef = 50;
	int fmt = 0;                  // 0 = MA, 1 = DB, 2 = RI
	int seenopt = 0, v2 = 0, order = 0, hasorder = 0;
	int ptype = 0;                // 0 = S、1 = Y、2 = Z、3 = H、4 = G
	int mform = 0;                // [Matrix Format] 0 = Full、1 = Lower、2 = Upper   // order : 0 = 21_12 (1.1 の 2 ポート)、1 = 12_21
	int nports2 = 0, nfreq2 = 0, nref = 0, refopen = 0, indata = 0, info = 0, done = 0;
	double *zref = (double *)malloc((size_t)np * sizeof(double));
	int mixed = 0;                // [Mixed-Mode Order] : 行 i は mk[i] = D / C / S、ポート mp[i], mq[i]
	char *mk = (char *)calloc((size_t)np, 1);
	int *mp = (int *)calloc((size_t)2 * np, sizeof(int)), *mq = &mp[np];
	double *v = NULL;
	int nv = 0, cv = 0;
	const char *err = NULL;

	char *line = buf;
	while ((line != NULL) && !done && (err == NULL)) {
		char *nl = strchr(line, '\n');
		if (nl != NULL) *nl = '\0';
		char *next = (nl != NULL) ? (nl + 1) : NULL;
		char *bang = strchr(line, '!');
		if (bang != NULL) *bang = '\0';
		for (char *c = line; *c; c++) {
			if (*c == '\r') *c = ' ';
		}
		char *p = line;
		while (*p && isspace((unsigned char)*p)) p++;

		if (info) {
			if (ihead(p, "[End Information]")) info = 0;
		}
		else if (*p == '\0') {
			// 空行
		}
		else if (*p == '#') {
			// オプション行 (2 行目以降は無視するのが仕様)
			if (!seenopt) {
				seenopt = 1;
				char *tok[16];
				const int nt = tokenize(p + 1, " \t", tok, 16);
				if (nt == 16) err = "too many tokens in the option line";
				for (int i = 0; (i < nt) && (err == NULL); i++) {
					if (ieq(tok[i], "Hz")) unit = 1;
					else if (ieq(tok[i], "kHz")) unit = 1e3;
					else if (ieq(tok[i], "MHz")) unit = 1e6;
					else if (ieq(tok[i], "GHz")) unit = 1e9;
					else if (ieq(tok[i], "S")) ptype = 0;
					else if (ieq(tok[i], "Y")) ptype = 1;
					else if (ieq(tok[i], "Z")) ptype = 2;
					else if (ieq(tok[i], "H")) ptype = 3;
					else if (ieq(tok[i], "G")) ptype = 4;
					else if (ieq(tok[i], "MA")) fmt = 0;
					else if (ieq(tok[i], "DB")) fmt = 1;
					else if (ieq(tok[i], "RI")) fmt = 2;
					else if (ieq(tok[i], "R") && (i + 1 < nt)) {
						if (!str_real(tok[++i], &rdef) || !(rdef > 0)) err = "reference resistance must be positive";
					}
					else err = "unknown token in the option line";
				}
			}
		}
		else if (*p == '[') {
			refopen = 0;
			char *close = strchr(p, ']');
			char *arg = (close != NULL) ? (close + 1) : p;
			if (ihead(p, "[Version]")) {
				if (!(atof(arg) >= 2)) err = "unsupported [Version]";
				v2 = 1;
			}
			else if (ihead(p, "[Number of Ports]")) {
				if (arg_int(arg, &nports2)) err = "invalid [Number of Ports]";
			}
			else if (ihead(p, "[Two-Port Data Order]")) {
				char *tok[4];
				const int nt = tokenize(arg, " \t", tok, 4);
				hasorder = 1;
				if ((nt == 1) && !strcmp(tok[0], "12_21")) order = 1;
				else if ((nt == 1) && !strcmp(tok[0], "21_12")) order = 0;
				else err = "invalid [Two-Port Data Order]";
			}
			else if (ihead(p, "[Number of Frequencies]")) {
				if (arg_int(arg, &nfreq2)) err = "invalid [Number of Frequencies]";
			}
			else if (ihead(p, "[Number of Noise Frequencies]")) { }
			else if (ihead(p, "[Reference]")) {
				refopen = 1;
				p = arg;
			}
			else if (ihead(p, "[Matrix Format]")) {
				char *tok[4];
				const int nt = tokenize(arg, " \t", tok, 4);
				if ((nt == 1) && ieq(tok[0], "Full")) mform = 0;
				else if ((nt == 1) && ieq(tok[0], "Lower")) mform = 1;
				else if ((nt == 1) && ieq(tok[0], "Upper")) mform = 2;
				else err = "invalid [Matrix Format]";
			}
			else if (ihead(p, "[Mixed-Mode Order]")) {
				mixed = 1;
				if (mixed_order(arg, np, mk, mp, mq)) err = "invalid [Mixed-Mode Order]";
			}
			else if (ihead(p, "[Network Data]")) indata = 1;
			else if (ihead(p, "[Noise Data]") || ihead(p, "[End]")) done = 1;
			else if (ihead(p, "[Begin Information]")) info = 1;
			// それ以外のキーワードは読み飛ばす
		}
		else if (refopen) {
			// [Reference] の続きの行
		}
		else {
			if (v2 && !indata) err = "data outside [Network Data]";
			else if (scan_numbers(p, &v, &nv, &cv)) err = "non-numeric data";
		}

		// [Reference] の値 (キーワード行の残り、または続きの行)
		if ((err == NULL) && refopen) {
			double *rv = NULL;
			int nrv = 0, crv = 0;
			if (scan_numbers(p, &rv, &nrv, &crv)) err = "invalid [Reference]";
			for (int i = 0; (err == NULL) && (i < nrv); i++) {
				if (nref >= np) err = "too many [Reference] values";
				else if (!(rv[i] > 0)) err = "reference resistance must be positive";
				else zref[nref++] = rv[i];
			}
			free(rv);
			if (nref == np) refopen = 0;
		}
		line = next;
	}
	free(buf);

	if ((err == NULL) && !seenopt) err = "missing option line (#)";
	if ((err == NULL) && v2) {
		if (nports2 != np) err = "[Number of Ports] does not match the number of terminal pairs";
		else if ((nref != 0) && (nref != np)) err = "[Reference] needs one value per port";
		else if (!indata) err = "missing [Network Data]";
	}
	if ((err == NULL) && !v2) {
		const int ne = ext_ports(b->fn);
		if ((ne > 0) && (ne != np)) err = "file extension .sNp/.yNp/.zNp does not match the number of terminal pairs";
	}
	if ((err == NULL) && (ptype >= 3)) {
		if (np != 2) err = "H / G parameters need 2 ports";
		else if (mixed || (mform != 0)) err = "H / G parameters need [Matrix Format] Full and no [Mixed-Mode Order]";
	}
	for (int i = 0; (err == NULL) && mixed && (ptype == 0) && (nref == np) && (i < np); i++) {
		if (zref[mp[i]] != zref[mq[i]]) err = "mixed-mode S needs equal [Reference] values in a pair";
	}
	// 2.0 の 2 ポートは [Two-Port Data Order] が必須 (並びを推測しない)
	if ((err == NULL) && v2 && (np == 2) && !hasorder) err = "missing [Two-Port Data Order]";

	// 周波数ごとの記録 : f + 2 ne 個の数 (Full は ne = np^2、Lower / Upper は
	// 三角部分の np (np + 1)/2 個を行ごとに : Lower は行 i の列 1..i、Upper は列 i..np)。
	// ファイル上の m 番目の値 -> (mi[m], mj[m])。2 ポートの 21_12 (Full のみ) は列優先
	const int ne = (mform == 0) ? (np * np) : ((np * (np + 1)) / 2);
	const int rec = 1 + (2 * ne);
	int *mi = (int *)malloc((size_t)ne * sizeof(int));
	int *mj = (int *)malloc((size_t)ne * sizeof(int));
	{
		int m = 0;
		for (int i = 0; i < np; i++) {
			const int j0 = (mform == 2) ? i : 0;
			const int j1 = (mform == 1) ? i : (np - 1);
			for (int j = j0; j <= j1; j++) {
				mi[m] = i;
				mj[m] = j;
				if ((mform == 0) && (np == 2) && (order == 0)) {
					mi[m] = m % np;
					mj[m] = m / np;
				}
				m++;
			}
		}
	}
	int nf = 0;
	if (err == NULL) {
		int pos = 0;
		while ((err == NULL) && (pos < nv)) {
			if ((nf > 0) && (v[pos] <= v[(size_t)(nf - 1) * rec])) {
				// 1.1 の 2 ポートは周波数が戻ったら雑音パラメータ
				if (!v2 && (np == 2)) break;
				err = "frequencies must be strictly increasing";
			}
			else if (pos + rec > nv) err = "incomplete data record";
			else {
				if (nf * rec != pos) memmove(v + (size_t)nf * rec, v + pos, (size_t)rec * sizeof(double));
				nf++;
				pos += rec;
			}
		}
	}
	if ((err == NULL) && (nf == 0)) err = "no frequency points";
	if ((err == NULL) && v2 && (nfreq2 > 0) && (nfreq2 != nf)) err = "[Number of Frequencies] does not match the data";

	if (err == NULL) {
		b->nf = nf;
		b->freq = (double *)malloc((size_t)nf * sizeof(double));
		b->s = (d_complex_t *)malloc((size_t)nf * np * np * sizeof(d_complex_t));
		b->zr = (double *)malloc((size_t)np * sizeof(double));
		for (int i = 0; i < np; i++) {
			b->zr[i] = (v2 && (nref == np)) ? zref[i] : rdef;
		}
		b->ptype = ptype;
		// 1.1 の Y / Z は R で規格化されている (Z = z R、Y = y/R)。2.0 は規格化しない
		const double scale = v2 ? 1 : ((ptype == 2) ? rdef : ((ptype == 1) ? (1 / rdef) : 1));
		for (int k = 0; k < nf; k++) {
			const double *r = v + (size_t)k * rec;
			b->freq[k] = r[0] * unit;
			for (int m = 0; m < ne; m++) {
				const int i = mi[m], j = mj[m];
				const double x = r[1 + (2 * m)], y = r[2 + (2 * m)];
				d_complex_t sv;
				if (fmt == 2) sv = d_complex(x, y);
				else if (fmt == 1) sv = d_polar_deg(pow(10, x / 20), y);
				else sv = d_polar_deg(x, y);
				sv = d_rmul(scale, sv);
				// H / G (1.1) : 11 と 22 だけ規格化されている (H : 11 が Ω、22 が S。G は逆)
				if ((ptype >= 3) && !v2 && (i == j)) sv = d_rmul(((ptype == 3) == (i == 0)) ? rdef : (1 / rdef), sv);
				if (!isfinite(sv.r) || !isfinite(sv.i) || !isfinite(b->freq[k])) err = "non-finite data";
				b->s[((size_t)k * np + i) * np + j] = sv;
				// Lower / Upper は対称に埋める
				if (mform != 0) b->s[((size_t)k * np + j) * np + i] = sv;
			}
		}
	}
	if ((err == NULL) && mixed) {
		d_complex_t *w = (d_complex_t *)malloc((size_t)np * np * sizeof(d_complex_t));
		for (int k = 0; k < nf; k++) mixed_to_single(np, ptype, mk, mp, mq, &b->s[(size_t)k * np * np], w);
		free(w);
	}
	free(mk);
	free(mp);
	free(mi);
	free(mj);
	free(v);
	free(zref);
	if (err != NULL) {
		snprintf(msg, nmsg, "%s : %s", b->fn, err);
		return 1;
	}
	return 0;
}

// 周波数 f がファイルの範囲内 (端点は相対 1e-9 まで許す) なら 1
int sp_covers(const sblock_t *b, double f)
{
	const double lo = b->freq[0], hi = b->freq[b->nf - 1];
	return (f >= lo * (1 - 1e-9)) && (f <= hi * (1 + 1e-9));
}

// 周波数 f の S 行列 (隣接 2 点の実部・虚部の線形補間、範囲外は端の値)
void sp_interp(const sblock_t *b, double f, d_complex_t *s)
{
	const int nn = b->np * b->np;
	int k = 0;
	double t = 0;
	if ((b->nf == 1) || (f <= b->freq[0])) {
		k = 0;
		t = 0;
	}
	else if (f >= b->freq[b->nf - 1]) {
		k = b->nf - 2;
		t = 1;
	}
	else {
		int lo = 0, hi = b->nf - 1;
		while (hi - lo > 1) {
			const int mid = (lo + hi) / 2;
			if (b->freq[mid] <= f) lo = mid;
			else hi = mid;
		}
		k = lo;
		t = (f - b->freq[lo]) / (b->freq[hi] - b->freq[lo]);
	}
	for (int m = 0; m < nn; m++) {
		const d_complex_t s0 = b->s[(size_t)k * nn + m];
		if ((b->nf == 1) || (t == 0)) {
			s[m] = s0;
		}
		else {
			const d_complex_t s1 = b->s[(size_t)(k + 1) * nn + m];
			s[m] = d_add(d_rmul(1 - t, s0), d_rmul(t, s1));
		}
	}
}

void sp_free(sblock_t *b)
{
	free(b->node);
	free(b->freq);
	free(b->s);
	free(b->zr);
}
