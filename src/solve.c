/*
solve.c

周波数掃引 : 各周波数で MNA 行列を組み立て LU 分解し、
ポートごとに 1A 電流源励振で Zin を求める。
独立電源 (vsource/isource) がある場合は追加で 1 回解いて節点電圧をログ出力する。

acceleration = 1 のときは、直近に LU 分解した行列を右前処理に使う GMRES
(iterative.c) で解き、収束しないときだけその周波数で LU を取り直す。
掃引点が密なほど O(n^3) の LU の回数が減る。既定 (acceleration = 0) は
従来どおり毎周波数 LU。

compression = 1 のときは密行列を一切作らない : Lp は H 行列 (hmatrix.c)、
MNA の疎部は三つ組 (mna_sparse)、前処理は葉ブロック消去 + Schur 補元
(precond.c) で、行列フリーの GMRES (gmres_hmat) で解く。
*/

#include "peec.h"

// GMRES の相対残差の収束判定 (Zin には ~1e-8 の相対誤差で伝わる)
#define ACCEL_TOL 1e-10

// acceleration = 1 の状態 (前処理 LU と統計)
typedef struct {
	int    n;
	d_complex_t *a;               // 現在の周波数の行列 (未分解のまま保持)
	d_complex_t *alu;             // 前処理の LU 因子
	int    *apiv;
	int    havelu;                // alu が有効か
	int    fresh;                 // この周波数で LU を取り直したか
	int    nlu, ngm;              // LU 回数 / GMRES で解けた右辺の数
	long   itsum;                 // GMRES の総反復数
} accel_t;

// compression = 1 の状態 (疎部・圧縮ブロック・前処理・統計)
typedef struct {
	mna_sparse_t sp;
	hblock_t blk[HBLK_MAX];       // Lp と (容量性なら) P
	int    nblk;
	struct hmat_t *hpot;          // 電位係数 P の H 行列 (peec_t の hlp とは別)
	struct precond_t *pc;
	long   itsum;                 // GMRES の総反復数
	int    nrhs;                  // 解いた右辺の数
} comp_t;

// 1 本の右辺を解く。戻り値 0 = 正常 / 1 = 特異
static int accel_rhs(accel_t *ac, d_complex_t *b)
{
	if (!ac->fresh) {
		const int it = gmres_solve(ac->n, ac->a, ac->alu, ac->apiv, b, ACCEL_TOL);
		if (it >= 0) {
			ac->ngm++;
			ac->itsum += it;
			return 0;
		}
		// 前処理が古い : この周波数で LU を取り直す
		memcpy(ac->alu, ac->a, (size_t)ac->n * ac->n * sizeof(d_complex_t));
		if (lu_decomp(ac->n, ac->alu, ac->apiv) >= 0) return 1;
		ac->fresh = 1;
		ac->nlu++;
	}
	lu_solve(ac->n, ac->alu, ac->apiv, b);
	return 0;
}

/*
1 本の右辺を解く (3 経路の分岐を 1 箇所にまとめる)。

  compression = 1 : 行列フリー GMRES (未収束はエラー)
  acceleration = 1 : 前処理 LU 再利用の GMRES (accel_rhs)
  既定             : 密 LU の代入

戻り値 0 = 正常 / 1 = エラー (メッセージは出力済み)
*/
static int lin_rhs(const peec_t *p, double f, comp_t *cp, accel_t *ac,
	const d_complex_t *a, const int *piv, d_complex_t *b, FILE *fp_log)
{
	if (p->compress) {
		const int it = gmres_hmat(p, &cp->sp, cp->blk, cp->nblk, cp->pc, b, ACCEL_TOL);
		if (it < 0) {
			printf("*** compression : GMRES did not converge at f = %.5e Hz\n", f);
			fprintf(fp_log, "*** compression : GMRES did not converge at f = %.5e Hz\n", f);
			return 1;
		}
		cp->itsum += it;
		cp->nrhs++;
		return 0;
	}
	if (p->accel) {
		if (accel_rhs(ac, b)) {
			printf("*** singular matrix at f = %.5e Hz\n", f);
			fprintf(fp_log, "*** singular matrix at f = %.5e Hz\n", f);
			return 1;
		}
		return 0;
	}
	lu_solve(p->nunknown, a, piv, b);

	return 0;
}

// 解に有限でない値があれば 1 (NaN / inf を出力に書いて正常終了しない)
static int nonfinite(const d_complex_t *x, size_t n, const char *what, double f, FILE *fp_log)
{
	for (size_t i = 0; i < n; i++) {
		if (!isfinite(x[i].r) || !isfinite(x[i].i)) {
			printf("*** the solution (%s) is not finite at f = %.5e Hz\n", what, f);
			fprintf(fp_log, "*** the solution (%s) is not finite at f = %.5e Hz\n", what, f);
			return 1;
		}
	}
	return 0;
}

static void print_vnode(const peec_t *p, const d_complex_t *x, double f, FILE *fp_log)
{
	fprintf(fp_log, "=== node voltage === (f = %.5e Hz)\n", f);
	fprintf(fp_log, "  %s\n", "node      real[V]      imag[V]       |V|[V]");
	for (int id = 0; id <= p->maxid; id++) {
		const int m = p->nodemap[id];
		if (m == -2) continue;
		const d_complex_t v = (m < 0) ? d_complex(0, 0) : x[m];
		fprintf(fp_log, "%6d %12.4e %12.4e %12.4e\n", id, v.r, v.i, d_abs(v));
	}
}

/*
Z 行列 -> S 行列 (電力波の定義、Kurokawa)

    S = F (Z - Z0) (Z + Z0)^-1 F^-1,   F = diag(1 / (2 sqrt(z0_i)))

基準抵抗 z0 は実数 (port キーの第 3 引数) なので、成分で書くと

    S_ij = sqrt(z0_j / z0_i) * [(Z - Z0)(Z + Z0)^-1]_ij

全ポートの z0 が等しいときは教科書どおりの (Z - Z0)(Z + Z0)^-1 に一致する。
(Z + Z0) の逆行列は既存の複素 LU で単位ベクトルを解いて作る (ポート数は小さい)。
戻り値 : 0 = 正常、非 0 = (Z + Z0) が特異
*/
static int z_to_s(peec_t *p, int ifreq, d_complex_t *m, d_complex_t *minv,
	d_complex_t *col, int *piv)
{
	const int np = p->nport;

	// M = Z + Z0
	for (int i = 0; i < np; i++) {
		for (int j = 0; j < np; j++) {
			d_complex_t v = p->zmat[ZIDX(p, ifreq, i, j)];
			if (i == j) v = d_add(v, d_complex(p->port[i].z0, 0));
			m[(size_t)i * np + j] = v;
		}
	}

	if (lu_decomp(np, m, piv) >= 0) return 1;

	// M^-1 を列ごとに求める
	for (int k = 0; k < np; k++) {
		memset(col, 0, (size_t)np * sizeof(d_complex_t));
		col[k] = d_complex(1, 0);
		lu_solve(np, m, piv, col);
		for (int i = 0; i < np; i++) {
			minv[(size_t)i * np + k] = col[i];
		}
	}

	// S = sqrt(z0_j / z0_i) * (Z - Z0) M^-1
	for (int i = 0; i < np; i++) {
		for (int j = 0; j < np; j++) {
			d_complex_t s = d_complex(0, 0);
			for (int k = 0; k < np; k++) {
				d_complex_t nk = p->zmat[ZIDX(p, ifreq, i, k)];
				if (i == k) nk = d_sub(nk, d_complex(p->port[i].z0, 0));
				s = d_add(s, d_mul(nk, minv[(size_t)k * np + j]));
			}
			const double f = sqrt(p->port[j].z0 / p->port[i].z0);
			p->smat[ZIDX(p, ifreq, i, j)] = d_rmul(f, s);
		}
	}

	return 0;
}

/*
セル電荷 q[0 .. ncell) を解ベクトル b から取り出す。
圧縮経路では電荷が未知数そのものなので直接読む。密経路は q = C v
(v は各セルのノード電位、基準ノードは 0 V)。ポート励振と平面波励振で共通。
*/
static int cell_charges(const peec_t *p, int comp, double fpw, const d_complex_t *b, d_complex_t *q)
{
	// 平面波 (fpw > 0) + 曲面の誘電体 : 分極が作る電位 φ を引く (q = C (V - φ))
	d_complex_t *phi = NULL;
	if (!comp && (fpw > 0) && (p->ndbody > 0)) {
		pw_wave_t w[PW_WMAX];
		const double kw = 2 * PI * fpw / C0;
		const int nw = pw_waves(p, kw, w);
		phi = (d_complex_t *)calloc((size_t)p->ncell, sizeof(d_complex_t));
		if ((phi == NULL) || dsurf_vinc(p, fpw, w, nw, kw, phi)) {
			printf("%s\n", "*** memory allocation error (cell charges)");
			free(phi);
			return 1;
		}
	}
	for (int m = 0; m < p->ncell; m++) {
		d_complex_t v = d_complex(0, 0);
		if (comp) {
			v = b[p->offQ + m];
		}
		else {
			for (int l = 0; l < p->ncell; l++) {
				const int im = p->nodemap[p->cellid[l]];
				d_complex_t vl = (im < 0) ? d_complex(0, 0) : b[im];
				if (phi != NULL) vl = d_sub(vl, phi[l]);
				v = d_add(v, d_mul(p->cmat[(size_t)m * p->ncell + l], vl));
			}
		}
		q[m] = v;
	}
	free(phi);
	return 0;
}


int solve(peec_t *p, FILE *fp_log)
{
	const int n = p->nunknown;
	const int comp = p->compress;
	// 電荷が陽な未知数か (圧縮経路と basis = 1)
	const int qexp = (p->offQ < p->nunknown);
	int ret = 1;

	// 密行列は compression = 1 では確保しない (それが目的)
	d_complex_t *a = NULL;
	int *piv = NULL;
	if (!comp) {
		a = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t));
		piv = (int *)malloc((size_t)n * sizeof(int));
	}
	d_complex_t *b = (d_complex_t *)malloc((size_t)n * sizeof(d_complex_t));
	p->zin = (d_complex_t *)malloc((size_t)p->nport * p->nfreq * sizeof(d_complex_t));

	// 多ポートの Z / S 行列と、Z -> S 変換の作業領域
	const size_t nmat = (size_t)p->nfreq * p->nport * p->nport;
	const int np = p->nport;
	p->zmat = (d_complex_t *)malloc(nmat * sizeof(d_complex_t));
	p->smat = (d_complex_t *)malloc(nmat * sizeof(d_complex_t));
	d_complex_t *sm   = (d_complex_t *)malloc((size_t)np * np * sizeof(d_complex_t));
	d_complex_t *sinv = (d_complex_t *)malloc((size_t)np * np * sizeof(d_complex_t));
	d_complex_t *scol = (d_complex_t *)malloc((size_t)np * sizeof(d_complex_t));
	int *spiv = (int *)malloc((size_t)np * sizeof(int));

	// 平面波入射 (planewave) : 各ポートの端子電圧と、分布 (distribution = 1)・
	// 近傍界 (nearfield)・遠方界 (farfield : 散乱界と RCS) があれば誘起電流。
	// 近傍界はさらに誘起電荷も使う。
	if (p->pw) {
		p->voc = (d_complex_t *)malloc((size_t)p->nport * p->nfreq * sizeof(d_complex_t));
		if ((p->dist || (p->nnf > 0) || (p->ffnth > 0)) && (p->nseg > 0)) {
			p->segipw = (d_complex_t *)malloc((size_t)p->nfreq * p->nseg * sizeof(d_complex_t));
		}
		// basis = 1 の遠方界 (散乱界) は傾斜関数の振幅 j omega q も使う
		if (((p->nnf > 0) || ((p->basis || (p->ndbody > 0)) && (p->ffnth > 0))) && p->capacitance && (p->ncell > 0)) {
			p->cellqpw = (d_complex_t *)malloc((size_t)p->nfreq * p->ncell * sizeof(d_complex_t));
		}
	}

	// 電流・電荷分布 (distribution = 1)。ポートごとに保持する (多ポートの
	// クロストーク解析用)。遠方界 (farfield) と近傍界 (nearfield) は
	// port #1 の列だけを使う。
	if ((p->dist || (p->ffnth > 0) || (p->nnf > 0) || (p->ncf > 0)) && (p->nseg > 0)) {
		p->segi = (d_complex_t *)malloc(
			(size_t)p->nfreq * p->nport * p->nseg * sizeof(d_complex_t));
	}
	if ((p->dist || (p->nnf > 0) || ((p->basis || (p->ndbody > 0)) && (p->ffnth > 0))) && p->capacitance && (p->ncell > 0)) {
		p->cellq = (d_complex_t *)malloc(
			(size_t)p->nfreq * p->nport * p->ncell * sizeof(d_complex_t));
	}

	// 磁性体の磁化の状態 (遠方界・近傍界・芯の中の場)
	const int nms = (((p->msf != NULL) || (p->vsf != NULL)) && ((p->ffnth > 0) || (p->nnf > 0) || (p->ncf > 0))) ? msurf_nstate(p) : 0;
	if (nms > 0) {
		p->msx = (d_complex_t *)malloc((size_t)p->nfreq * p->nport * nms * sizeof(d_complex_t));
		if (p->pw) p->msxpw = (d_complex_t *)malloc((size_t)p->nfreq * nms * sizeof(d_complex_t));
	}

	// acceleration = 1 : 前処理 LU (行列と同サイズ) を別に持つ
	accel_t ac;
	memset(&ac, 0, sizeof(accel_t));
	ac.n = n;
	ac.a = a;
	if (p->accel) {
		ac.alu = (d_complex_t *)malloc((size_t)n * n * sizeof(d_complex_t));
		ac.apiv = (int *)malloc((size_t)n * sizeof(int));
	}

	// compression = 1 : 疎部と前処理 (周波数ごとに作り直す)
	comp_t cp;
	memset(&cp, 0, sizeof(comp_t));

	if ((b == NULL) || (p->zin == NULL) ||
	    (!comp && ((a == NULL) || (piv == NULL))) ||
	    (p->zmat == NULL) || (p->smat == NULL) ||
	    (sm == NULL) || (sinv == NULL) || (scol == NULL) || (spiv == NULL) ||
	    (p->pw && (p->voc == NULL)) ||
	    ((nms > 0) && ((p->msx == NULL) || (p->pw && (p->msxpw == NULL)))) ||
	    ((p->nseg > 0) && (p->dist || (p->ffnth > 0) || (p->nnf > 0)) && ((p->segi == NULL) || (p->pw && (p->segipw == NULL)))) ||
	    ((p->nseg > 0) && (p->ncf > 0) && (p->segi == NULL)) ||
	    (p->accel && ((ac.alu == NULL) || (ac.apiv == NULL)))) {
		printf("%s\n", "*** memory allocation error (matrix)");
		goto done;
	}

	for (int b2 = 0; b2 < p->nml; b2++) {
		for (int ifreq = 0; ifreq < p->nfreq; ifreq++) {
			if (xs_toobig(&p->ml[b2], freq_at(p, ifreq))) goto done;
		}
	}

	for (int ifreq = 0; ifreq < p->nfreq; ifreq++) {
		const double f = freq_at(p, ifreq);

		// 遅延ありのときは部分要素が周波数依存になるので毎回作り直す
		if (p->retardation) {
			// 圧縮経路は密な Lp も C = P^-1 も作らない (H 行列が持つ)
			if (!comp) {
				lp_fill(p, f, fp_log);
				if (pot_fill(p, f, fp_log)) goto done;
				if (basis_fill(p, f, fp_log)) goto done;
			}
		}
		else if ((p->ndbody > 0) && dsurf_lossy(p)) {
			// 曲面の誘電体の損失・分散 : 電位係数が周波数による
			if (pot_fill(p, f, fp_log)) goto done;
		}
		// 磁性体の透磁率の分散 : 部分インダクタンスが周波数による
		if (((p->msf != NULL) || (p->vsf != NULL)) && msurf_freq(p, f)) goto done;

		if (qexp && (p->ndbody > 0) && dsurf_lowrank(p, f)) goto done;
		if (comp) {
			// H 行列は静的なら初回だけ、遅延ありなら周波数ごとに作る
			// (遅延ありではカーネルが周波数依存になる)
			if ((p->hlp == NULL) || p->retardation) {
				hmat_free(p->hlp);
				p->hlp = hmat_build(p, f, fp_log);
				if (p->hlp == NULL) {
					printf("*** compression : Lp H-matrix build failed at f = %.5e Hz\n", f);
					fprintf(fp_log, "*** compression : Lp H-matrix build failed at f = %.5e Hz\n", f);
					goto done;
				}
			}
			cp.nblk = 0;
			cp.blk[cp.nblk].off = p->offS;
			cp.blk[cp.nblk].n = p->nseg;
			cp.blk[cp.nblk].h = p->hlp;
			cp.blk[cp.nblk].scale = d_complex(0, -2 * PI * f);
			cp.nblk++;
			// 容量性 PEEC : 電荷ブロック (カーネル P、係数 1)
			if (p->capacitance && (p->ncell > 0)) {
				if ((cp.hpot == NULL) || p->retardation || dsurf_lossy(p)) {
					hmat_free(cp.hpot);
					cp.hpot = hmat_build_pot(p, f, fp_log);
					if (cp.hpot == NULL) {
						printf("*** compression : P H-matrix build failed at f = %.5e Hz\n", f);
						fprintf(fp_log, "*** compression : P H-matrix build failed at f = %.5e Hz\n", f);
						goto done;
					}
				}
				cp.blk[cp.nblk].off = p->offQ;
				cp.blk[cp.nblk].n = p->ncell;
				cp.blk[cp.nblk].h = cp.hpot;
				cp.blk[cp.nblk].scale = d_complex(1, 0);
				cp.nblk++;
			}
			mna_sparse(p, f, &cp.sp);
			pc_free(cp.pc);
			cp.pc = pc_build(p, &cp.sp, cp.blk, cp.nblk);
			if (cp.pc == NULL) {
				printf("*** compression : preconditioner failed at f = %.5e Hz (floating node?)\n", f);
				fprintf(fp_log, "*** compression : preconditioner failed at f = %.5e Hz\n", f);
				goto done;
			}
		}
		else {
			mna_assemble(p, f, a);
			int ising = -1;
			if (!p->accel) {
				ising = lu_decomp(n, a, piv);
			}
			else {
				// 初回だけここで LU。以後は accel_rhs() が GMRES で解き、
				// 収束しないときだけ取り直す。
				ac.fresh = 0;
				if (!ac.havelu) {
					memcpy(ac.alu, a, (size_t)n * n * sizeof(d_complex_t));
					ising = lu_decomp(n, ac.alu, ac.apiv);
					ac.havelu = 1;
					ac.fresh = 1;
					ac.nlu++;
				}
			}
			if (ising >= 0) {
				printf("*** singular matrix at f = %.5e Hz (row %d : floating node or ideal voltage source loop?)\n", f, ising);
				fprintf(fp_log, "*** singular matrix at f = %.5e Hz (row %d)\n", f, ising);
				goto done;
			}
		}

		// ポート j に 1A を注入し、全ポート i の端子電圧を読む。
		// 他のポートには電流を強制していない = 開放条件なので、これがそのまま
		// Z 行列の第 j 列 (Z[i][j] = V_i / I_j, I_j = 1A) になる。
		// 対角が従来の Zin。
		for (int j = 0; j < p->nport; j++) {
			mna_rhs_port(p, j, b);
			if (lin_rhs(p, f, &cp, &ac, a, piv, b, fp_log)) goto done;
			if (nonfinite(b, (size_t)n, "port excitation", f, fp_log)) goto done;
			for (int i = 0; i < p->nport; i++) {
				const int i1 = p->nodemap[p->port[i].n1];
				const int i2 = p->nodemap[p->port[i].n2];
				const d_complex_t v1 = (i1 < 0) ? d_complex(0, 0) : b[i1];
				const d_complex_t v2 = (i2 < 0) ? d_complex(0, 0) : b[i2];
				p->zmat[ZIDX(p, ifreq, i, j)] = d_sub(v1, v2);
			}
			p->zin[(size_t)j * p->nfreq + ifreq] = p->zmat[ZIDX(p, ifreq, j, j)];

			// 分布はポート j を 1A で励振したときの解から取る
			// (遠方界は port #1 = j 0 の列だけを使う)
			// 区間電流 : 未知数ベクトルの [offS, offS + nseg) がそのまま枝電流
			if (p->segi != NULL) {
				for (int m = 0; m < p->nseg; m++) {
					p->segi[DIDX(p, ifreq, j, m)] = b[p->offS + m];
				}
			}
			if ((nms > 0) && msurf_state(p, &b[p->offS], NULL, 0, 0, &p->msx[(((size_t)ifreq * p->nport) + j) * nms])) {
				printf("%s\n", "*** memory allocation error (mball / mrod / mprism)");
				goto done;
			}
			// セル電荷 (cell_charges : 圧縮経路は未知数、密経路は q = C v)
			if (p->cellq != NULL) {
				if (cell_charges(p, qexp, 0, b, &p->cellq[QIDX(p, ifreq, j, 0)])) goto done;
			}
		}

		// Z -> S (基準抵抗はポートごとの z0)
		if (z_to_s(p, ifreq, sm, sinv, scol, spiv)) {
			printf("*** singular (Z + Z0) at f = %.5e Hz\n", f);
			fprintf(fp_log, "*** singular (Z + Z0) at f = %.5e Hz\n", f);
			goto done;
		}

		if (nonfinite(&p->smat[ZIDX(p, ifreq, 0, 0)], (size_t)np * np, "S parameters", f, fp_log)) goto done;

		// 平面波入射 : ポートには何もスタンプされていない (= 開放) ので、
		// 端子間電圧がそのまま開放端電圧 Voc になる
		if (p->voc != NULL) {
			if (mna_rhs_planewave(p, f, b)) goto done;
			if (lin_rhs(p, f, &cp, &ac, a, piv, b, fp_log)) goto done;
			if (nonfinite(b, (size_t)n, "plane wave", f, fp_log)) goto done;
			for (int i = 0; i < p->nport; i++) {
				const int i1 = p->nodemap[p->port[i].n1];
				const int i2 = p->nodemap[p->port[i].n2];
				const d_complex_t v1 = (i1 < 0) ? d_complex(0, 0) : b[i1];
				const d_complex_t v2 = (i2 < 0) ? d_complex(0, 0) : b[i2];
				p->voc[(size_t)i * p->nfreq + ifreq] = d_sub(v1, v2);
			}
			// 誘起電流分布 (EMC イミュニティ : 構造上に流れる電流)
			if (p->segipw != NULL) {
				for (int m = 0; m < p->nseg; m++) {
					p->segipw[(size_t)ifreq * p->nseg + m] = b[p->offS + m];
				}
			}
			if (nms > 0) {
				pw_wave_t w[PW_WMAX];
				const double kw = 2 * PI * f / C0;
				const int nw = pw_waves(p, kw, w);
				if (msurf_state(p, &b[p->offS], w, nw, kw, &p->msxpw[(size_t)ifreq * nms])) {
					printf("%s\n", "*** memory allocation error (mball / mrod / mprism)");
					goto done;
				}
			}
			// 誘起電荷 (近傍界の -grad phi 項に使う)
			if (p->cellqpw != NULL) {
				if (cell_charges(p, qexp, f, b, &p->cellqpw[(size_t)ifreq * p->ncell])) goto done;
			}
		}

		if (p->nsrc > 0) {
			mna_rhs_sources(p, b);
			if (lin_rhs(p, f, &cp, &ac, a, piv, b, fp_log)) goto done;
			if (nonfinite(b, (size_t)n, "sources", f, fp_log)) goto done;
			print_vnode(p, b, f, fp_log);
		}
	}

	// acceleration の統計 (LU の削減量と GMRES の平均反復数)
	if (p->accel) {
		fprintf(fp_log, "acceleration : %d LU for %d frequencies, %d GMRES solves (avg %.1f iterations)\n",
			ac.nlu, p->nfreq, ac.ngm, (ac.ngm > 0) ? ((double)ac.itsum / ac.ngm) : 0.0);
	}
	// compression の統計 (反復数とメモリ : 密行列 (MNA + Lp) との比較)
	if (comp && (cp.nrhs > 0)) {
		const double hm = hmat_memory_mb(p->hlp) + hmat_memory_mb(cp.hpot)
			+ pc_memory_mb(cp.pc);
		const double dm = hmat_dense_mb(n) + hmat_dense_mb(p->nseg)
			+ (p->capacitance ? hmat_dense_mb(p->ncell) : 0);
		fprintf(fp_log, "compression : %d GMRES solves (avg %.1f iterations), %.2f MB (dense MNA + Lp %.2f MB, %.1fx)\n",
			cp.nrhs, (double)cp.itsum / cp.nrhs, hm, dm, (hm > 0) ? (dm / hm) : 0);
	}
	ret = 0;

done:
	free(a);
	free(b);
	free(piv);
	free(sm);
	free(sinv);
	free(scol);
	free(spiv);
	free(ac.alu);
	free(ac.apiv);
	mna_sparse_free(&cp.sp);
	pc_free(cp.pc);
	hmat_free(cp.hpot);

	return ret;
}
