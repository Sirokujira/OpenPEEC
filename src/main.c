/*
OpenPEEC Version 1.0.0

準静的 PEEC (部分要素等価回路) 回路ソルバー : solver main
*/

#include "peec.h"

#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static const char *args(int, char *[], int *);
static void monitor(FILE *fp, const char *str);
static double walltime(void);

int main(int argc, char *argv[])
{
	const char errfmt[] = "*** file %s open error.\n";
	char str[8192];               // BUFSIZ は MSVC で 512 (8 導体の行列の行が入らない)
	FILE *fp_in = NULL, *fp_log = NULL;
	peec_t peec;

	// arguments
	int nthread = 1;
	const char *fn_in = args(argc, argv, &nthread);

	// set number of threads
#ifdef _OPENMP
	omp_set_num_threads(nthread);
#endif

	const double cpu0 = walltime();

	// input data
	if ((fp_in = fopen(fn_in, "r")) == NULL) {
		printf(errfmt, fn_in);
		exit(1);
	}

	// open log file
	if ((fp_log = fopen(FN_LOG, "w")) == NULL) {
		printf(errfmt, FN_LOG);
		exit(1);
	}

	// logo
	// (sprintf は macOS の AppleClang で非推奨警告になるので snprintf を使う)
	snprintf(str, sizeof(str), "<<< %s Ver.%d.%d.%d >>>",
		PROGRAM, VERSION_MAJOR, VERSION_MINOR, VERSION_BUILD);
	monitor(fp_log, str);
#ifdef _OPENMP
	snprintf(str, sizeof(str), "CPU, thread=%d", nthread);
#else
	snprintf(str, sizeof(str), "%s", "CPU, no OpenMP");
#endif
	monitor(fp_log, str);

	// input
	if (input_data(fp_in, fp_log, &peec)) {
		fprintf(fp_log, "%s\n", "*** input data error");
		peec_free(&peec);
		fclose(fp_log);
		fclose(fp_in);
		exit(1);
	}
	fclose(fp_in);
	printf("title = %s\n", peec.title);
	fprintf(fp_log, "title = %s\n", peec.title);
	snprintf(str, sizeof(str), "R=%d C=%d L=%d K=%d T=%d source=%d wire=%d plate=%d diel=%d port=%d frequency=%d",
		peec.nres, peec.ncap, peec.nind, peec.nmut, peec.ntl, peec.nsrc,
		peec.nwire, peec.nplate, peec.ndiel, peec.nport, peec.nfreq);
	monitor(fp_log, str);
	for (int b = 0; b < peec.nml; b++) {
		snprintf(str, sizeof(str), "mtl %d : %d conductors + reference, length = %g m", b + 1, peec.ml[b].n, peec.ml[b].len);
		monitor(fp_log, str);
		if (peec.ml[b].nwx > 0) {
			// 断面から求めた行列 (そのまま入力に書ける形)
			// C*tand は被覆があるときの誘電損 (G = ω C*tand)。入力には無いので表示だけ
			const double *mat[5] = {peec.ml[b].l, peec.ml[b].c, peec.ml[b].r, peec.ml[b].rs, peec.ml[b].cd};
			const char *key[5] = {"mtl_l", "mtl_c", "mtl_r", "mtl_rs", "C*tand"};
			for (int k = 0; k < 5; k++) {
				if (((k == 2) || (k == 3)) && !(peec.ml[b].sig > 0)) continue;
				if ((k == 4) && (!peec.ml[b].usecd || !(peec.ml[b].tand + peec.ml[b].tandc > 0))) continue;
				int len = snprintf(str, sizeof(str), "  %s =", key[k]);
				for (int i = 0; i < peec.ml[b].n; i++) {
					for (int j = 0; j <= i; j++) {
						len += snprintf(&str[len], sizeof(str) - len, " %.10e", mat[k][(i * peec.ml[b].n) + j]);
					}
				}
				monitor(fp_log, str);
			}
		}
	}
	for (int b = 0; b < peec.nsb; b++) {
		snprintf(str, sizeof(str), "sparam %d : %s (%c parameters, %d ports, %d frequencies %g - %g Hz, Zr = %g ohm%s)",
			b + 1, peec.sb[b].fn, "SYZHG"[peec.sb[b].ptype], peec.sb[b].np, peec.sb[b].nf, peec.sb[b].freq[0],
			peec.sb[b].freq[peec.sb[b].nf - 1], peec.sb[b].zr[0], (peec.sb[b].np > 1) ? " at port 1" : "");
		monitor(fp_log, str);
	}

	// setup : ワイヤ分割 -> 部分インダクタンス -> 電位係数 -> MNA 番号付け
	if (wire_build(&peec, fp_log)) {
		peec_free(&peec);
		fclose(fp_log);
		exit(1);
	}
	// 導体形状が無ければ遠方界・近傍界・分布は書けない (ログのファイル名の一覧も揃える)
	if ((peec.nseg <= 0) && ((peec.ffnth > 0) || (peec.nnf > 0) || peec.dist)) {
		snprintf(str, sizeof(str), "%s", "*** warning : farfield / nearfield / distribution need conductor geometry, ignored");
		monitor(fp_log, str);
		peec.ffnth = peec.nnf = peec.dist = 0;
	}
	// 準静的な部分要素をここで 1 回作る (容量セル数は MNA 番号付けに必要)。
	// 遅延ありのときは solve() が周波数ごとに作り直す。
	// compression = 1 は密な Lp を作らない (H 行列は solve() が組む)。
	if (!peec.compress) {
		if ((peec.nseg > 0) &&
		    ((peec.lp = (d_complex_t *)malloc((size_t)peec.nseg * peec.nseg * sizeof(d_complex_t))) == NULL)) {
			printf("*** memory allocation error (partial inductance, %d cells)\n", peec.nseg);
			peec_free(&peec);
			fclose(fp_log);
			exit(1);
		}
		lp_fill(&peec, 0, fp_log);
		// 磁性体 (mball / mrod) の分を Lp に足す (準静的。μr が一定ならここで 1 回だけ。
		// 分散があるときは準備だけで、solve() が周波数ごとに msurf_freq() で足す)
		if ((peec.nmbody > 0) && msurf_lp(&peec, fp_log)) {
			peec_free(&peec);
			fclose(fp_log);
			exit(1);
		}
	}
	if (pot_fill(&peec, 0, fp_log) || basis_fill(&peec, 0, fp_log)) {
		peec_free(&peec);
		fclose(fp_log);
		exit(1);
	}
	if (mna_numbering(&peec, fp_log)) {
		peec_free(&peec);
		fclose(fp_log);
		exit(1);
	}
	// 磁性体の直流重畳 : L-I 曲線 (dcsweep) の後で、dcbias の動作点の微分透磁率を決める
	if (sat_sweep(&peec, fp_log) || sat_bias(&peec, fp_log)) {
		peec_free(&peec);
		fclose(fp_log);
		exit(1);
	}
	// spice = 1 : 準静的な部分要素 (f = 0) を書き出す。遅延ありでは solve() が
	// Lp / C を周波数ごとに作り直すので、その前にここで書く
	if (output_spice(&peec, FN_CIR, fp_log)) {
		peec_free(&peec);
		fclose(fp_log);
		exit(1);
	}

	const double cpu1 = walltime();

	// solve
	if (solve(&peec, fp_log)) {
		peec_free(&peec);
		fclose(fp_log);
		exit(1);
	}

	const double cpu2 = walltime();

	// output
	output_zin(&peec, fp_log);
	output_spara(&peec, fp_log);
	if (output_csv(&peec, FN_CSV) || output_touchstone(&peec) ||
	    output_touchstone2(&peec, FN_TS2) ||
	    output_passivity(&peec, FN_PASS, fp_log) ||
	    output_vectfit(&peec, FN_VF, fp_log) ||
	    output_mixed(&peec, FN_MM, fp_log) ||
	    output_dist(&peec, FN_DIST) || output_far(&peec, FN_FAR, fp_log) ||
	    output_farpw(&peec, FN_FARPW, fp_log) ||
	    output_near(&peec, FN_NEAR, FN_NEARPW, fp_log) ||
	    output_core(&peec, FN_CORE, fp_log) ||
	    output_pw(&peec, FN_PW, fp_log) || output_tran(&peec, FN_TRAN, fp_log)) {
		peec_free(&peec);
		fclose(fp_log);
		exit(1);
	}
	snprintf(str, sizeof(str), "output filename : %s, %s, peec.s%dp",
		FN_LOG, FN_CSV, peec.nport);
	if (peec.nmm > 0) {
		strcat(str, ", ");
		strcat(str, FN_MM);
	}
	if (peec.dist) {
		strcat(str, ", ");
		strcat(str, FN_DIST);
	}
	if (peec.ffnth > 0) {
		strcat(str, ", ");
		strcat(str, FN_FAR);
		if (peec.pw) {
			strcat(str, ", ");
			strcat(str, FN_FARPW);
		}
	}
	if (peec.spice) {
		strcat(str, ", ");
		strcat(str, FN_CIR);
	}
	if (peec.tsver == 2) {
		strcat(str, ", ");
		strcat(str, FN_TS2);
	}
	if (peec.passchk) {
		strcat(str, ", ");
		strcat(str, FN_PASS);
	}
	if (peec.vfnp > 0) {
		strcat(str, ", ");
		strcat(str, FN_VF);
		if (peec.vfspice) {
			strcat(str, ", ");
			strcat(str, FN_VFCIR);
		}
		if (peec.vftran) {
			strcat(str, ", ");
			strcat(str, FN_VFTRAN);
		}
	}
	if (peec.nnf > 0) {
		strcat(str, ", ");
		strcat(str, FN_NEAR);
		if (peec.pw) {
			strcat(str, ", ");
			strcat(str, FN_NEARPW);
		}
	}
	if (peec.ncf > 0) {
		strcat(str, ", ");
		strcat(str, FN_CORE);
	}
	if (peec.satn > 0) {
		strcat(str, ", ");
		strcat(str, FN_SAT);
	}
	if (peec.dcfield) {
		strcat(str, ", ");
		strcat(str, FN_BDC);
	}
	if (peec.dcspice) {
		strcat(str, ", ");
		strcat(str, FN_LICIR);
	}
	if (peec.dsdiv > 0) {
		strcat(str, ", ");
		strcat(str, FN_LI);
	}
	if (peec.pw) {
		strcat(str, ", ");
		strcat(str, FN_PW);
	}
	if (peec.tran) {
		strcat(str, ", ");
		strcat(str, FN_TRAN);
	}
	monitor(fp_log, str);

	// cpu time
	snprintf(str, sizeof(str), "cpu time : setup %.3f s, solve %.3f s",
		cpu1 - cpu0, cpu2 - cpu1);
	monitor(fp_log, str);

	monitor(fp_log, "=== normal end ===");

	peec_free(&peec);
	fclose(fp_log);

	return 0;
}


static const char *args(int argc, char *argv[], int *nthread)
{
	const char *fn_in = NULL;
	const char usage[] = "Usage : peec [-n <thread>] <datafile>";

	if (argc < 2) {
		printf("%s\n", usage);
		exit(0);
	}

	while (--argc) {
		++argv;
		if (!strcmp(*argv, "-n")) {
			if (--argc) {
				if (!str_int(*++argv, nthread) || (*nthread > 1024)) {
					printf("*** invalid number of threads : %s\n", *argv);
					exit(1);
				}
				if (*nthread < 1) *nthread = 1;
			}
			else {
				break;
			}
		}
		else if (!strcmp(*argv, "--help")) {
			printf("%s\n", usage);
			exit(0);
		}
		else if (!strcmp(*argv, "--version")) {
			printf("%s Ver.%d.%d.%d\n", PROGRAM, VERSION_MAJOR, VERSION_MINOR, VERSION_BUILD);
			exit(0);
		}
		else {
			fn_in = *argv;
		}
	}

	if ((fn_in == NULL) || (fn_in[0] == '\0')) {
		printf("%s\n", usage);
		exit(0);
	}

	return fn_in;
}


// stdout とログの両方に出力
static void monitor(FILE *fp, const char *str)
{
	printf("%s\n", str);
	fflush(stdout);
	fprintf(fp, "%s\n", str);
	fflush(fp);
}


static double walltime(void)
{
#ifdef _OPENMP
	return omp_get_wtime();
#else
	return (double)clock() / CLOCKS_PER_SEC;
#endif
}
