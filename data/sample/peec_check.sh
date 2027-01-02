#!/bin/sh
# peec_check.sh — OpenPEEC 検証 (CI 用)
#
# data/sample/ の各ケースを実行し、zin.csv / peec.log を解析解と比較する。
# 期待値の導出は各 .peec ファイルのコメント参照。
#
# 使い方 : peec_check.sh <peec 実行ファイル> [作業ディレクトリ]
#   実行ファイルは相対パスでもよい (下で絶対パスに直す)。

set -e

PEEC="$1"
WORK="${2:-.}"
SRC="$(cd "$(dirname "$0")" && pwd)"
TWOPI=6.283185307179586

if [ -z "$PEEC" ]; then
	echo "Usage: peec_check.sh <peec> [workdir]" >&2
	exit 2
fi

# run() は作業ディレクトリへ cd してから実行するので、相対パスのままだと
# そこから解決できずに "No such file or directory" になる。ここで絶対パスに
# 直しておき、bin/peec と "$PWD/bin/peec" のどちらで呼ばれても動くようにする。
# (?:[/\\]* は Windows のドライブレター表記 C:/... を絶対パスとして扱うため)
case "$PEEC" in
	/* | ?:[/\\]*) ;;
	*) PEEC="$(pwd)/$PEEC" ;;
esac

# ビルド前に呼ばれたときは早めに止める (存在しないと全ケースが同じ理由で
# 落ちて原因が見えにくい)。Windows で拡張子なしのパスを渡す場合もあるので
# .exe も見る。
if [ ! -x "$PEEC" ] && [ ! -x "$PEEC.exe" ]; then
	echo "*** $PEEC が見つからない (先に cmake --build build を実行する)" >&2
	exit 2
fi

mkdir -p "$WORK"
status=0
csv="$WORK/zin.csv"
log="$WORK/peec.log"

# run <input.peec> : 実行して normal end を確認
run() {
	(cd "$WORK" && "$PEEC" -n 2 "$1" > /dev/null)
	grep -q "normal end" "$log"
}

# chk <label> <actual> <expected> <tol> : 相対誤差判定
chk() {
	awk -v a="$2" -v e="$3" -v tol="$4" -v lb="$1" 'BEGIN {
		d = (a - e) / e; ad = (d < 0) ? -d : d;
		printf "%-24s actual=%.6g expected=%.6g -> %s %+.4f%%\n", lb, a, e, (ad <= tol) ? "OK" : "NG", d * 100;
		exit (ad <= tol) ? 0 : 1
	}' || status=1
}

# 1 行目のデータ行から L = Xin / (2 pi f) と Rin を取り出す
getL() { awk -F, -v tp="$TWOPI" 'NR==2{printf "%.9e", $4/(tp*$2)}' "$csv"; }
getR() { awk -F, 'NR==2{print $3}' "$csv"; }
# "PEEC: capacitive cells = N, total capacitance = C F" から C を取り出す
getC() { grep "total capacitance" "$log" | tail -1 | awk '{print $(NF-1)}'; }

# peec.log の "S<i><j>" 表の 1 行目から実部 / 虚部を取り出す
getS() { awk -v k="$1" -v c="$2" '$0 == k {found = 1; next} found && (++n == 2) {print $(c + 1); exit}' "$log"; }

echo "--- MNA (lumped elements)"
# (a) 直列 RLC : Rin(f0)=50, Xin(f0)~0, Xin(2f0)=47.43416
cp "$SRC/rlc_series.peec" "$WORK/"
run rlc_series.peec
chk "RLC Rin(f0)" "$(awk -F, 'NR==2{print $3}' "$csv")" 50.0 0.005
awk -F, 'NR==2 {
	x = $4; ax = (x < 0) ? -x : x;
	printf "%-24s actual=%.6g -> %s (|Xin| <= 0.05)\n", "RLC Xin(f0)", x, (ax <= 0.05) ? "OK" : "NG";
	exit (ax <= 0.05) ? 0 : 1
}' "$csv" || status=1
chk "RLC Xin(2f0)" "$(awk -F, 'NR==3{print $4}' "$csv")" 47.43416 0.005

# (a2) 対数掃引 : f0/10 .. 10 f0 を 2 分割 -> 幾何中点がちょうど f0 になる。
#      X(u f0) = sqrt(L/C) (u - 1/u) : X(0.1 f0) = -313.06549, X(10 f0) = +313.06549
sed 's|^frequency = .*|frequency = 5.0329212e5 5.0329212e7 2 log|' \
	"$SRC/rlc_series.peec" > "$WORK/rlc_log.peec"
run rlc_log.peec
chk "RLC log Xin(f0/10)" "$(awk -F, 'NR==2{print $4}' "$csv")" -313.06549 0.005
chk "RLC log Rin(mid=f0)" "$(awk -F, 'NR==3{print $3}' "$csv")" 50.0 0.005
awk -F, 'NR==3 {
	x = $4; ax = (x < 0) ? -x : x;
	printf "%-24s actual=%.6g -> %s (|Xin| <= 0.05)\n", "RLC log Xin(mid=f0)", x, (ax <= 0.05) ? "OK" : "NG";
	exit (ax <= 0.05) ? 0 : 1
}' "$csv" || status=1
chk "RLC log Xin(10f0)" "$(awk -F, 'NR==4{print $4}' "$csv")" 313.06549 0.005

echo "--- PEEC partial inductance"
# (b) 単線ワイヤ : Lp=1.320380e-6 H, Rin(DC)=5.48810e-3 ohm
cp "$SRC/wire_single.peec" "$WORK/"
run wire_single.peec
chk "wire L (ndiv=1)" "$(getL)" 1.320380e-6 0.001
chk "wire Rin (DC)" "$(getR)" 5.48810e-3 0.005
# 細線カーネルを自己項・相互項で統一しているので L は分割数に依存しない
sed 's/5.8e7 1$/5.8e7 8/' "$SRC/wire_single.peec" > "$WORK/wire_ndiv8.peec"
run wire_ndiv8.peec
chk "wire L (ndiv=8)" "$(getL)" 1.320380e-6 0.001

# (c) 正方ループ : L=7.24689e-7 H
cp "$SRC/loop_square.peec" "$WORK/"
run loop_square.peec
chk "loop L" "$(getL)" 7.24689e-7 0.02

# --- helix (らせん / 円形ループの生成子 : wire 列への展開)
# (ar) 円形ループ : L = mu0 R [ln(8R/a) - 2] = 5.886857e-7 H (細線の閉形式、外部 L)。
#      72 角形は円より僅かに小さい (実測 -0.10%)。許容 0.5%。
cp "$SRC/loop_circle.peec" "$WORK/"
run loop_circle.peec
chk "helix circle L" "$(getL)" "$(awk 'BEGIN {pi = 3.14159265358979324;
	printf "%.9e", 4e-7*pi * 0.1 * (log(8*0.1/1e-3) - 2)}')" 0.005

# (as) 同軸 2 円ループ : Maxwell の公式 M = mu0 sqrt(R1 R2) [(2/k - k) K(k) - (2/k) E(k)]、
#      k^2 = 4 R1 R2/((R1+R2)^2 + d^2)。K, E は AGM 反復 (コードと独立)。
#      Z 行列表の Z21 から Im Z21 = 2 pi f M を読む。許容 0.5%。
getZ() { awk -v k="$1" -v c="$2" '$0 == k {found = 1; next} found && (++n == 2) {print $(c + 1); exit}' "$log"; }
cp "$SRC/loops_coaxial.peec" "$WORK/"
run loops_coaxial.peec
chk "helix coaxial M (Z21)" "$(getZ Z21 2)" "$(awk 'BEGIN {
	pi = 3.14159265358979324; mu0 = 4e-7*pi; R1 = 0.1; R2 = 0.05; d = 0.05;
	k2 = 4*R1*R2/((R1+R2)^2 + d^2); k = sqrt(k2); kp = sqrt(1 - k2);
	a = 1; b = kp; c = k; s = 0; pw = 0.5;
	for (i = 0; i < 40; i++) { s += pw*c*c; pw *= 2; an = (a+b)/2; bn = sqrt(a*b); c = (a-b)/2; a = an; b = bn; if (c < 1e-17) break }
	K = pi/(2*a); E = K*(1 - s);
	M = mu0*sqrt(R1*R2)*((2/k - k)*K - (2/k)*E);
	printf "%.9e", 2*pi*1e6*M}')" 0.005
# 相反性 Z12 = Z21 (別ポート励振の解どうし)
chk "helix coaxial Z12 = Z21" "$(getZ Z12 2)" "$(getZ Z21 2)" 0.000001

# (at) 左巻き 2.5 巻きらせん : DC 抵抗 = 折れ線長/(sigma pi a^2) (区間は弦)、
#      終点 (-0.02, 0, -0.0125) を node = で明示して繋ぐ (幾何の座標マージ判定)。
cp "$SRC/helix_dc.peec" "$WORK/"
run helix_dc.peec
chk "helix Rdc (left-handed)" "$(getR)" "$(awk 'BEGIN {pi = 3.14159265358979324;
	seg = sqrt((2*0.02*sin(pi/24))^2 + (0.0125/60)^2);
	printf "%.9e", 60*seg/(5.8e7*pi*2.5e-7)}')" 0.000001

echo "--- skin effect"
# (d) 低周波 : Rin=5.494087e-3 ohm, L_tot=1.370349e-6 H (内部 L -> mu0 l/(8 pi))
cp "$SRC/wire_skin.peec" "$WORK/"
run wire_skin.peec
chk "skin LF Rin" "$(getR)" 5.494087e-3 0.005
chk "skin LF L(ext+int)" "$(getL)" 1.370349e-6 0.005

# (e) 高周波 : Rin -> l/(2 pi a delta sigma) = 0.0415230 ohm (曲率補正 +0.33%)
cp "$SRC/wire_skin_hf.peec" "$WORK/"
run wire_skin_hf.peec
chk "skin HF Rin" "$(getR)" 0.0415230 0.01

echo "--- capacitive PEEC (potential coefficients)"
# (f) 単線の対無限遠容量 : 8.42673e-12 F
cp "$SRC/wire_cap.peec" "$WORK/"
run wire_cap.peec
chk "wire Ctotal" "$(getC)" 8.42673e-12 0.001

# (g) 平行 2 線の対無限遠容量 (相互電位係数の検証) : 1.0202867e-11 F
cp "$SRC/twowire_cap.peec" "$WORK/"
run twowire_cap.peec
chk "two-wire Ctotal" "$(getC)" 1.0202867e-11 0.001

# (h) 電気的に小さいループでは容量を入れても Zin が変わらないこと
awk '{print} /^title = /{print "capacitance = 1"}' "$SRC/loop_square.peec" > "$WORK/loop_cap.peec"
run loop_cap.peec
chk "loop L (with C)" "$(getL)" 7.24689e-7 0.02

# (i) フル PEEC (L+P+R) : ダイポールが容量性から誘導性へ移る直列共振を持つこと
cp "$SRC/dipole_full.peec" "$WORK/"
run dipole_full.peec
awk -F, 'NR>1 {
	if ($4 < 0) neg = 1;
	if (neg && ($4 > 0)) pos = 1;
} END {
	printf "%-24s %s (series resonance present)\n", "dipole Xin sign change", pos ? "OK" : "NG";
	exit pos ? 0 : 1
}' "$csv" || status=1

echo "--- retardation (full-wave PEEC)"
# (j) 半波長ダイポール : Xin の零交差で l/lambda = 0.478、Rin = 73.1 ohm (教科書値)
cp "$SRC/dipole_halfwave.peec" "$WORK/"
run dipole_halfwave.peec
res=$(awk -F, 'NR>1 {
	f = $2; r = $3; x = $4;
	if (pf && (px < 0) && (x >= 0) && !done) {
		u = -px / (x - px);              # Xin の零交差を線形補間
		printf "%.9e %.9e", (pf + u*(f-pf)) / 2.99792458e8, pr + u*(r-pr);
		done = 1;
	}
	pf = f; pr = r; px = x;
}' "$csv")
if [ -z "$res" ]; then
	echo "*** no resonance (Xin zero crossing) in dipole_halfwave sweep" >&2
	status=1
else
	chk "dipole l/lambda" "${res% *}" 0.478 0.05
	chk "dipole Rin at res." "${res#* }" 73.1 0.10
fi

# (k) 微小ダイポール : R_rad = 20 pi^2 (l/lambda)^2 = 0.123541 ohm
cp "$SRC/dipole_short.peec" "$WORK/"
run dipole_short.peec
chk "short dipole R_rad" "$(getR)" 0.123541 0.05

# 低周波では遅延ありでも準静的な結果に一致すること
awk '{print} /^title = /{print "retardation = 1"}' "$SRC/loop_square.peec" > "$WORK/loop_ret.peec"
run loop_ret.peec
chk "loop L (retarded)" "$(getL)" 7.24689e-7 0.02

# (an) 遅延 x 面セル : ストリップダイポール。遅延ありの検証はこれまで全て
#      細線だったので、面セル (リボン) 経路にも番人を置く。
#      教科書値 (l = 0.478 lambda、Rin = 73.1 ohm) と、同じ帯を bar
#      (等価半径の細線 = 独立経路) でモデル化したものとの相互検証。
# resonance <label> : Xin の零交差を線形補間して "l/lambda Rin" を返す
resonance() {
	awk -F, 'NR>1 {
		f = $2; r = $3; x = $4;
		if (pf && (px < 0) && (x >= 0) && !done) {
			u = -px / (x - px);
			printf "%.9e %.9e", (pf + u*(f-pf)) / 2.99792458e8, pr + u*(r-pr);
			done = 1;
		}
		pf = f; pr = r; px = x
	}' "$csv"
}
cp "$SRC/strip_dipole_ret.peec" "$WORK/"
run strip_dipole_ret.peec
sp=$(resonance)
cp "$SRC/strip_dipole_ret_bar.peec" "$WORK/"
run strip_dipole_ret_bar.peec
sb=$(resonance)
if [ -z "$sp" ] || [ -z "$sb" ]; then
	echo "*** no resonance in strip dipole sweep (plate='$sp' bar='$sb')" >&2
	status=1
else
	chk "strip dip l/lambda" "${sp% *}" 0.478 0.05
	chk "strip dip Rin at res." "${sp#* }" 73.1 0.10
	chk "strip dip f vs bar" "${sp% *}" "${sb% *}" 0.03
	chk "strip dip Rin vs bar" "${sp#* }" "${sb#* }" 0.05
fi

echo "--- acceleration (sweep-reuse GMRES)"
# 掃引 LU 再利用 GMRES (acceleration = 1) が密 LU と同じ結果になること。
# 収束判定 1e-10 なので Zin の差は ~1e-9 以下になるはず (判定は 1e-8)。
accel_cmp() {
	paste -d, "$WORK/zin_ref.csv" "$csv" | awk -F, -v lb="$1" 'NR > 1 {
		dr = $3 - $10; di = $4 - $11;
		e = sqrt((dr * dr) + (di * di)) / (sqrt(($3 * $3) + ($4 * $4)) + 1);
		if (e > mx) mx = e; n++
	} END {
		ok = (n > 0) && (mx <= 1e-8);
		printf "%-24s rows=%d max|dZ|/(|Z|+1)=%.3e -> %s\n", lb, n, mx, ok ? "OK" : "NG";
		exit ok ? 0 : 1
	}' || status=1
}
# (v2) フル PEEC (L+P+R) の掃引
cp "$SRC/dipole_full.peec" "$WORK/"
run dipole_full.peec
cp "$csv" "$WORK/zin_ref.csv"
awk '{print} /^title = /{print "acceleration = 1"}' "$SRC/dipole_full.peec" > "$WORK/dipole_full_ac.peec"
run dipole_full_ac.peec
accel_cmp "accel full PEEC sweep"
# (w2) 遅延あり (行列が毎周波数変わる) でも一致すること
cp "$SRC/dipole_halfwave.peec" "$WORK/"
run dipole_halfwave.peec
cp "$csv" "$WORK/zin_ref.csv"
awk '{print} /^title = /{print "acceleration = 1"}' "$SRC/dipole_halfwave.peec" > "$WORK/dipole_hw_ac.peec"
run dipole_hw_ac.peec
accel_cmp "accel retarded sweep"
# (x2) スレッド数不変性 : GMRES の内積・Gram-Schmidt は直列、
#      行列ベクトル積は行ごとに独立なのでビット単位で一致する
(cd "$WORK" && "$PEEC" -n 1 dipole_full_ac.peec > /dev/null)
cp "$csv" "$WORK/zin_ac_n1.csv"
(cd "$WORK" && "$PEEC" -n 4 dipole_full_ac.peec > /dev/null)
if cmp -s "$WORK/zin_ac_n1.csv" "$csv"; then
	printf "%-24s -> OK (-n 1 と -n 4 が完全一致)\n" "accel thread invariance"
else
	printf "%-24s -> NG (-n 1 と -n 4 が不一致)\n" "accel thread invariance" >&2
	status=1
fi

echo "--- rectangular bar conductors"
# (l) 角線の自己インダクタンス (Grover) と DC 抵抗
cp "$SRC/bar_single.peec" "$WORK/"
run bar_single.peec
chk "bar L (Grover)" "$(getL)" 1.141093e-6 0.005
chk "bar Rin (DC)" "$(getR)" 1.724138e-3 0.005

# (m) 薄板の対無限遠容量 (薄板 <-> 半径 w/4 の丸線)
cp "$SRC/bar_strip_cap.peec" "$WORK/"
run bar_strip_cap.peec
chk "strip Ctotal" "$(getC)" 9.782209e-12 0.005

# (n) 角線の表皮効果 (高周波極限 R -> l/(sigma delta P))
cp "$SRC/bar_skin.peec" "$WORK/"
run bar_skin.peec
chk "bar skin HF Rin" "$(getR)" 0.118589 0.01

# (bc) 角線の断面分割 (5 x 2 の体積セル) : f = 0.1 Hz で電流は一様、DC 抵抗は
#      厳密、L は Hoer-Love の加法性で分割前の矩形バーの体積積分 = Grover 式
cp "$SRC/bar_sub.peec" "$WORK/"
run bar_sub.peec
chk "bar sub Rin (DC)" "$(getR)" 1.724138e-3 1e-6
chk "bar sub L (Grover)" "$(getL)" 1.141093e-6 0.001
lsub52=$(getL)
sed 's/ 5.8e7 1 5 2$/ 5.8e7 1 10 4/' "$SRC/bar_sub.peec" > "$WORK/bar_sub104.peec"
run bar_sub104.peec
chk "bar sub L (10x4 = 5x2)" "$(getL)" "$lsub52" 2e-5
# 書き間違いは拒否されること : 分割数 0 (幅・厚み)
nbad=0
for sub in "1 0 2" "1 5 0"; do
	sed "s/ 5.8e7 1 5 2\$/ 5.8e7 $sub/" "$SRC/bar_sub.peec" > "$WORK/bar_bad.peec"
	if (cd "$WORK" && "$PEEC" -n 1 bar_bad.peec > bar_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
done
if [ "$nbad" -eq 2 ]; then
	printf "%-24s -> OK (2/2 malformed inputs rejected)\n" "bar sub parser guard"
else
	printf "%-24s -> NG (%d/2 malformed inputs rejected)\n" "bar sub parser guard" "$nbad" >&2
	status=1
fi

echo "--- surface (plate) conductors"
# (o) 正方形平板の対無限遠容量 : 8 分割と 16 分割から Richardson 補外
#     C_inf = 2 C_16 - C_8 を文献値 0.3667892 * 4 pi eps0 a = 4.08100e-11 F と比較
cp "$SRC/plate_cap.peec" "$WORK/"
run plate_cap.peec
c8=$(getC)
sed 's/5.8e7 8 8/5.8e7 16 16/' "$SRC/plate_cap.peec" > "$WORK/plate_cap16.peec"
run plate_cap16.peec
c16=$(getC)
chk "plate C (extrapolated)" "$(awk -v a="$c8" -v b="$c16" 'BEGIN{printf "%.9e", 2*b-a}')" 4.08100e-11 0.01

# (p) 帯のインダクタンス : 面積分 (plate) と GMD 近似 (bar) の相互検証
cp "$SRC/plate_strip.peec" "$WORK/"
run plate_strip.peec
chk "strip L (surface)" "$(getL)" 1.159664e-6 0.01

echo "--- volume conductor (plate ndivt)"
# (v) 厚板の帯 : 体積セル (Hoer-Love) の自己 L が Grover の角線式と一致し、
#     DC 抵抗が解析値かつ厚み層数に厳密に依存しないこと
cp "$SRC/plate_thick.peec" "$WORK/"
run plate_thick.peec
chk "thick plate L (Grover)" "$(getL)" 1.1237356e-6 0.005
chk "thick plate Rin (DC)" "$(getR)" 8.6206897e-4 0.001
rnt4=$(getR)
for nt in 1 2; do
	sed "s/16 1 4\$/16 1 $nt/" "$SRC/plate_thick.peec" > "$WORK/plate_thick_nt$nt.peec"
	run plate_thick_nt$nt.peec
	chk "thick plate R (ndivt=$nt)" "$(getR)" "$rnt4" 1e-6
done

# (w) 厚み方向の表皮効果 : 対称サンドイッチの R_ac/R_dc が層数を増やすと
#     1D スラブ解 Re[(1+j)X coth((1+j)X)] (X = t/2delta = 2) = 1.897806 に収束
cp "$SRC/plate_skin_layers.peec" "$WORK/"
run plate_skin_layers.peec
r12=$(awk -F, 'NR==2{rdc=$3} NR==3{printf "%.9e", $3/rdc}' "$csv")
chk "slab Rdc (sandwich)" "$(getR)" 1.724138e-4 0.001
for nt in 6 3; do
	sed "s/5.8e7 4 4 12\$/5.8e7 4 4 $nt/" "$SRC/plate_skin_layers.peec" > "$WORK/plate_skin_nt$nt.peec"
	run plate_skin_nt$nt.peec
	rat=$(awk -F, 'NR==2{rdc=$3} NR==3{printf "%.9e", $3/rdc}' "$csv")
	if [ "$nt" = 6 ]; then r6=$rat; else r3=$rat; fi
done
# Richardson 補外 (O(層厚^2)) を解析値と比較。許容 3.5% の根拠は .peec を参照
chk "slab skin ratio (extr.)" "$(awk -v a="$r12" -v b="$r6" 'BEGIN{printf "%.9e", a + (a-b)/3}')" 1.897806 0.035
awk -v r3="$r3" -v r6="$r6" -v r12="$r12" 'BEGIN {
	d1 = r6 - r3; if (d1 < 0) d1 = -d1;
	d2 = r12 - r6; if (d2 < 0) d2 = -d2;
	ok = (d2 <= 0.35 * d1);
	printf "%-24s |r12-r6|=%.4f |r6-r3|=%.4f -> %s (<= 0.35)\n", "slab skin convergence", d2, d1, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
pext=$(awk -v a="$r12" -v b="$r6" 'BEGIN{printf "%.9e", a + (a-b)/3}')

# (bc) 同じ対称サンドイッチを断面分割した角線 (断面ごとに 1 ノード = VFI) で組む。
#      1D スラブ解への収束と、plate 版 (2 次元格子 + 体積セル) の補外値との一致
cp "$SRC/bar_skin_layers.peec" "$WORK/"
for nt in 12 6 3; do
	sed "s/ 5.8e7 4 1 12\$/ 5.8e7 4 1 $nt/" "$SRC/bar_skin_layers.peec" > "$WORK/bar_skin_nt$nt.peec"
	run bar_skin_nt$nt.peec
	rat=$(awk -F, 'NR==2{rdc=$3} NR==3{printf "%.9e", $3/rdc}' "$csv")
	if [ "$nt" = 12 ]; then b12=$rat; elif [ "$nt" = 6 ]; then b6=$rat; else b3=$rat; fi
done
bext=$(awk -v a="$b12" -v b="$b6" 'BEGIN{printf "%.9e", a + (a-b)/3}')
chk "bar slab ratio (extr.)" "$bext" 1.897806 0.035
awk -v r3="$b3" -v r6="$b6" -v r12="$b12" 'BEGIN {
	d1 = r6 - r3; if (d1 < 0) d1 = -d1;
	d2 = r12 - r6; if (d2 < 0) d2 = -d2;
	ok = (d2 <= 0.35 * d1);
	printf "%-24s |r12-r6|=%.4f |r6-r3|=%.4f -> %s (<= 0.35)\n", "bar slab convergence", d2, d1, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
chk "bar slab = plate slab" "$bext" "$pext" 0.005

# (be) 同じ対称サンドイッチの中心板を quad (厚み方向 nt 層) にする。多角形の層は
#      厚みのない面積分で結合するので nt = 6/12/24 で補外する
cp "$SRC/quad_skin_layers.peec" "$WORK/"
for nt in 24 12 6; do
	sed "s/ 5.8e7 4 4 24\$/ 5.8e7 4 4 $nt/" "$SRC/quad_skin_layers.peec" > "$WORK/quad_skin_nt$nt.peec"
	run quad_skin_nt$nt.peec
	rat=$(awk -F, 'NR==2{rdc=$3} NR==3{printf "%.9e", $3/rdc}' "$csv")
	if [ "$nt" = 24 ]; then q24=$rat; chk "quad slab Rdc (nt=24)" "$(getR)" 1.724138e-4 0.001;
	elif [ "$nt" = 12 ]; then q12=$rat; else q6=$rat; fi
done
qext=$(awk -v a="$q24" -v b="$q12" 'BEGIN{printf "%.9e", a + (a-b)/3}')
chk "quad slab ratio (extr.)" "$qext" 1.897806 0.035
awk -v r3="$q6" -v r6="$q12" -v r12="$q24" 'BEGIN {
	d1 = r6 - r3; if (d1 < 0) d1 = -d1;
	d2 = r12 - r6; if (d2 < 0) d2 = -d2;
	ok = (d2 <= 0.35 * d1);
	printf "%-24s |r24-r12|=%.4f |r12-r6|=%.4f -> %s (<= 0.35)\n", "quad slab convergence", d2, d1, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
chk "quad slab = plate slab" "$qext" "$pext" 0.005
# 書き間違いは拒否されること : 厚み方向の分割数 0 (quad / disk)
nbad=0
sed 's/ 5.8e7 4 4 24$/ 5.8e7 4 4 0/' "$SRC/quad_skin_layers.peec" > "$WORK/panel_bad.peec"
if (cd "$WORK" && "$PEEC" -n 1 panel_bad.peec > panel_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
sed 's/^\(disk = .*\)$/\1 0/' "$SRC/disk_annulus.peec" > "$WORK/panel_bad.peec"
if (cd "$WORK" && "$PEEC" -n 1 panel_bad.peec > panel_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
if [ "$nbad" -eq 2 ]; then
	printf "%-24s -> OK (2/2 malformed inputs rejected)\n" "panel ndivt parser guard"
else
	printf "%-24s -> NG (%d/2 malformed inputs rejected)\n" "panel ndivt parser guard" "$nbad" >&2
	status=1
fi

echo "--- panel conductors (quad / disk)"
# (x) 一般四辺形 : 正方形シートの DC 抵抗 (1 スクエアの解析値) と、
#     L の plate (矩形リボン閉形式 = 別経路の実装) との相互検証
#     許容 0.1% : 同じ格子を多角形経路とリボン経路で解いた結果なので実測は
#     1e-5 レベルで一致する。ここを締めておくと、両経路の外側求積を距離で
#     粗くする最適化 (ribbon_nq / POLY_R7) が壊れたときに検出できる。
cp "$SRC/quad_square.peec" "$WORK/"
run quad_square.peec
chk "quad sheet Rin (DC)" "$(getR)" 1.724138e-4 0.001
lq=$(getL)
cp "$SRC/quad_square_ref.peec" "$WORK/"
run quad_square_ref.peec
chk "quad sheet L vs plate" "$lq" "$(getL)" 0.001

# 表皮効果ありの高周波抵抗も plate と一致すること。パネルセルの断面は plate と
# 同じく格子の双対幅から幾何的に取る (不変条件 7) ので、合成式が同じ値を返す。
# 適用漏れがあると厚み方向の表皮効果 (delta < thick) が丸ごと落ちて R が
# 過小になる (1 GHz・厚さ 0.1 mm の銅シートで実測 -24% だった)。
for c in quad_square quad_square_ref; do
	sed -e 's/^title = /skineffect = 1\ntitle = /' -e 's/^frequency = .*/frequency = 1e9 1e9 0/' \
		"$SRC/$c.peec" > "$WORK/sk_$c.peec"
	run "sk_$c.peec"
	if [ "$c" = quad_square ]; then rq=$(getR); else rp=$(getR); fi
done
chk "quad sheet R vs plate (HF)" "$rq" "$rp" 0.001
# 合成式の DC 極限は幾何断面の抵抗に厳密に一致する (低周波で不連続が無いこと)
sed 's/^title = /skineffect = 1\ntitle = /' "$SRC/quad_square.peec" > "$WORK/sk_dc.peec"
run sk_dc.peec
chk "quad sheet R (skin at DC)" "$(getR)" 1.724138e-4 0.001

# (y) 台形シート : R = l ln(W2/W1)/(sigma t (W2-W1)) (1 次元 + くさび補正)
cp "$SRC/quad_taper.peec" "$WORK/"
run quad_taper.peec
chk "taper Rin (DC)" "$(getR)" 4.780325e-4 0.015

# (z) 円板の対無限遠容量 : 4/8 リングから Richardson 補外 -> 8 eps0 a
cp "$SRC/disk_cap.peec" "$WORK/"
run disk_cap.peec
cd4=$(getC)
sed 's/5.8e7 4 32/5.8e7 8 32/' "$SRC/disk_cap.peec" > "$WORK/disk_cap8.peec"
run disk_cap8.peec
cd8=$(getC)
chk "disk C (extrapolated)" "$(awk -v a="$cd4" -v b="$cd8" 'BEGIN{printf "%.9e", 2*b-a}')" 7.08335e-12 0.01

# (aa) 円環の広がり抵抗 : ln(2)/(2 pi sigma t)
cp "$SRC/disk_annulus.peec" "$WORK/"
run disk_annulus.peec
chk "annulus Rin (DC)" "$(getR)" 1.902031e-5 0.03
# (be) disk の厚み方向分割 : 同じノードを共有する同一層の並列なので DC 抵抗は
#      1 層と厳密に同じ (法線・層の複製・面外の多角形結合の経路を通す)
rann=$(getR)
sed 's/^\(disk = .*\)$/\1 3/' "$SRC/disk_annulus.peec" > "$WORK/disk_annulus_t3.peec"
run disk_annulus_t3.peec
chk "annulus Rin (nt=3 = 1)" "$(getR)" "$rann" 1e-6

echo "--- ground plane (image method)"
# (ab) 地板上の水平単線 : L = L_self - M(2h) (Grover)、R は鏡像の影響を受けない
cp "$SRC/wire_gp.peec" "$WORK/"
run wire_gp.peec
chk "wire-gp L (images)" "$(getL)" 5.953664e-7 0.001
chk "wire-gp Rin (DC)" "$(getR)" 5.48810e-3 0.005
# 対地板容量 (鏡像電荷 -q、ndiv = 1 で平均電位法と厳密に一致)
awk '{sub(/5.8e7 8$/, "5.8e7 1"); print} /^title = /{print "capacitance = 1"}' \
	"$SRC/wire_gp.peec" > "$WORK/wire_gp_cap.peec"
run wire_gp_cap.peec
chk "wire-gp C (to plane)" "$(getC)" 1.868849e-11 0.001

# (ac) λ/4 モノポール : イメージ理論により Zin = ダイポール/2 が
#      離散化レベルで厳密に成り立つ (許容は丸め誤差 + LU 順序差のマージン)
cp "$SRC/dipole_halfwave.peec" "$WORK/"
run dipole_halfwave.peec
cp "$csv" "$WORK/zin_dip.csv"
cp "$SRC/monopole_gp.peec" "$WORK/"
run monopole_gp.peec
paste -d, "$WORK/zin_dip.csv" "$csv" | awk -F, 'NR > 1 {
	dr = $10 - ($3 / 2); di = $11 - ($4 / 2);
	e = sqrt((dr * dr) + (di * di)) / ((sqrt(($3 * $3) + ($4 * $4)) / 2) + 1);
	if (e > mx) mx = e; n++
} END {
	ok = (n > 0) && (mx <= 1e-6);
	printf "%-24s rows=%d max|Zm-Zd/2|rel=%.3e -> %s\n", "monopole = dipole/2", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# 文献値アンカー : 共振で Rin = 36.55 ohm、共振周波数はダイポールと同一
res=$(awk -F, 'NR>1 {
	f = $2; r = $3; x = $4;
	if (pf && (px < 0) && (x >= 0) && !done) {
		u = -px / (x - px);
		printf "%.9e %.9e", (pf + u*(f-pf)) / 2.99792458e8, pr + u*(r-pr);
		done = 1;
	}
	pf = f; pr = r; px = x;
}' "$csv")
if [ -z "$res" ]; then
	echo "*** no resonance (Xin zero crossing) in monopole_gp sweep" >&2
	status=1
else
	chk "monopole res. f/c" "${res% *}" 0.478 0.05
	chk "monopole Rin at res." "${res#* }" 36.55 0.10
fi

echo "--- far field"
# far.csv (単一周波数) から最大 D [linear] を取り出す
getD() { awk -F, 'NR>1 {d = exp($8/10*log(10)); if (d > mx) mx = d} END {printf "%.6f", mx}' "$WORK/far.csv"; }
# peec.log の farfield 行から放射効率を取り出す
getEff() { grep "^farfield :" "$log" | tail -1 | sed 's/.*eff = \([0-9.eE+-]*\).*/\1/'; }

# (ad) 半波長ダイポール : D = 1.628 (正弦電流 kh = 1.5065 の解析値、
#      D = 2 max|F|^2/∫|F|^2 sin th dth, F = [cos(kh cos th)-cos(kh)]/sin th)
#      効率 ~ 1 : 遠方界の規格化 + 球面積分がポインティングの定理と整合すること
cp "$SRC/dipole_ff.peec" "$WORK/"
run dipole_ff.peec
dd=$(getD)
chk "dipole ff D" "$dd" 1.628 0.015
chk "dipole ff efficiency" "$(getEff)" 1.0 0.005

# (ae) 微小ダイポール : 軸方向電流なら分布に依らずパターンは sin^2 th で D = 1.5 (厳密)
awk '{print} /^title = /{print "farfield = 36 24"}' "$SRC/dipole_short.peec" > "$WORK/dipole_short_ff.peec"
run dipole_short_ff.peec
chk "short dipole D" "$(getD)" 1.5 0.005

# (af) モノポール (地板) : 上半球に同じ界・電力は半分なので D = 2 x ダイポール。
#      鏡像電流の遠方界と上半球積分の判定 (ダイポール側 (ad) と同一周波数で比較)
awk '{sub(/^frequency = .*/, "frequency = 1.4376e8 1.4376e8 0"); print}
     /^title = /{print "farfield = 18 24"}' "$SRC/monopole_gp.peec" > "$WORK/monopole_ff.peec"
run monopole_ff.peec
chk "monopole D = 2 x dipole" "$(awk -v m="$(getD)" -v d="$dd" 'BEGIN{printf "%.6f", m/d}')" 2.0 0.01
chk "monopole ff efficiency" "$(getEff)" 1.0 0.005

# (bb) 励振の重み (excitation) : 2 素子ダイポールアレイ (逆相・同相)
#      ffpin <ログ> : "farfield : ..." 行の Pin と eff
ffval() { awk -v key="$1" 'index($0, "farfield : f =") {i = index($0, key " = "); s = substr($0, i + length(key) + 3); split(s, a, " "); print a[1]; exit}' "$log"; }
cp "$SRC/array_dipoles.peec" "$WORK/"
run array_dipoles.peec
cp "$WORK/far.csv" "$WORK/far_arr.csv"
cp "$WORK/near.csv" "$WORK/near_arr.csv"
prad_arr=$(ffval Prad)
pin_arr=$(ffval Pin)
# 鏡映対称 + 反対称励振 : ±y 方向の遠方界と x = 0 面の E_z が厳密に 0
awk -F, 'NR > 1 {
	a = sqrt(($4 ^ 2) + ($5 ^ 2) + ($6 ^ 2) + ($7 ^ 2)); if (a > mx) mx = a;
	if (($2 + 0 == 90) && (($3 + 0 == 90) || ($3 + 0 == 270))) {if (!(a <= nul)) nul = a; n++}
} END {
	r = nul / mx; ok = (n == 2) && (r <= 1e-9);
	printf "%-24s |rE(+-y)|/max|rE|=%.3e -> %s (<= 1e-9)\n", "array antiphase null", r, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/far_arr.csv" || status=1
awk -F, 'NR > 1 {
	ez = sqrt(($9 ^ 2) + ($10 ^ 2)); if (!(ez <= mz)) mz = ez; if ($17 > me) me = $17; n++
} END {
	r = mz / me; ok = (n == 4) && (r <= 1e-9);
	printf "%-24s points=%d max|Ez|/max|E|=%.3e -> %s (<= 1e-9)\n", "array near Ez (x=0)", n, r, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/near.csv" || status=1
# Pin = Re(w^H Z w)/2 : Z は peec.s2p の S から Z = z0 (I+S)(I-S)^-1 (z0 = 50)
# s2z の出力 : 実部 Z11 Z12 Z21 Z22、続いて虚部 Z11 Z12 Z21 Z22
s2z() {
	awk 'function cm(ar, ai, br, bi) {MR = (ar * br) - (ai * bi); MI = (ar * bi) + (ai * br)}
	function cd(ar, ai, br, bi,   d) {d = (br * br) + (bi * bi); DR = ((ar * br) + (ai * bi)) / d; DI = ((ai * br) - (ar * bi)) / d}
	NF == 9 && $1 !~ /^[!#]/ {
		a11r = 1 - $2; a11i = -$3; a21r = -$4; a21i = -$5; a12r = -$6; a12i = -$7; a22r = 1 - $8; a22i = -$9;
		cm(a11r, a11i, a22r, a22i); dr = MR; di = MI; cm(a12r, a12i, a21r, a21i); dr -= MR; di -= MI;
		cd(a22r, a22i, dr, di); i11r = DR; i11i = DI; cd(-a12r, -a12i, dr, di); i12r = DR; i12i = DI;
		cd(-a21r, -a21i, dr, di); i21r = DR; i21i = DI; cd(a11r, a11i, dr, di); i22r = DR; i22i = DI;
		b11r = 1 + $2; b11i = $3; b21r = $4; b21i = $5; b12r = $6; b12i = $7; b22r = 1 + $8; b22i = $9;
		cm(b11r, b11i, i11r, i11i); z11 = MR; y11 = MI; cm(b12r, b12i, i21r, i21i); z11 += MR; y11 += MI;
		cm(b11r, b11i, i12r, i12i); z12 = MR; y12 = MI; cm(b12r, b12i, i22r, i22i); z12 += MR; y12 += MI;
		cm(b21r, b21i, i11r, i11i); z21 = MR; y21 = MI; cm(b22r, b22i, i21r, i21i); z21 += MR; y21 += MI;
		cm(b21r, b21i, i12r, i12i); z22 = MR; y22 = MI; cm(b22r, b22i, i22r, i22i); z22 += MR; y22 += MI;
		printf "%.10g %.10g %.10g %.10g %.10g %.10g %.10g %.10g\n", 50 * z11, 50 * z12, 50 * z21, 50 * z22, 50 * y11, 50 * y12, 50 * y21, 50 * y22; exit
	}' "$WORK/peec.s2p"
}
set -- $(s2z)
# 鏡像の判定 (bg) 用 : x 面の地板に平行な 1 素子 = Z22 - Z21 (対称なので平均をとる)
zimg_r=$(awk -v a="$1" -v b="$2" -v c="$3" -v d="$4" 'BEGIN {printf "%.10g", 0.5 * ((a + d) - (b + c))}')
zimg_x=$(awk -v a="$5" -v b="$6" -v c="$7" -v d="$8" 'BEGIN {printf "%.10g", 0.5 * ((a + d) - (b + c))}')
chk "array Pin = Re(wHZw)/2" "$(ffval Pin)" "$(awk -v a="$1" -v b="$2" -v c="$3" -v d="$4" 'BEGIN {printf "%.9e", 0.5 * (a + d - b - c)}')" 1e-5
chk "array ff eff (antiphase)" "$(ffval eff)" 1 0.005
sed 's/^excitation = 2 1 180$/excitation = 2 1 0/' "$SRC/array_dipoles.peec" > "$WORK/array_inphase.peec"
run array_inphase.peec
chk "array ff eff (in-phase)" "$(ffval eff)" 1 0.005
# 重ね合わせ : (1∠0°, 1∠90°) = port 1 単独 + j × port 2 単独 (全方向、rE の 4 成分)
sed -e '/^nearfield/d' -e 's/^excitation = 2 1 180$/excitation = 2 1 90/' "$SRC/array_dipoles.peec" > "$WORK/array_q.peec"
run array_q.peec
cp "$WORK/far.csv" "$WORK/far_q.csv"
sed -e '/^nearfield/d' -e '/^excitation = 2/d' "$SRC/array_dipoles.peec" > "$WORK/array_p1.peec"
run array_p1.peec
cp "$WORK/far.csv" "$WORK/far_p1.csv"
sed -e '/^nearfield/d' -e '/^excitation = 1/d' -e 's/^excitation = 2 1 180$/excitation = 2 1 0/' "$SRC/array_dipoles.peec" > "$WORK/array_p2.peec"
run array_p2.peec
awk -F, 'FILENAME == ARGV[1] && FNR > 1 {k = $2 SUBSEP $3; a1[k] = $4; b1[k] = $5; c1[k] = $6; d1[k] = $7; next}
FILENAME == ARGV[2] && FNR > 1 {k = $2 SUBSEP $3; a2[k] = $4; b2[k] = $5; c2[k] = $6; d2[k] = $7; next}
FILENAME == ARGV[3] && FNR > 1 {
	k = $2 SUBSEP $3;
	# F1 + j F2 : (re, im) = (r1 - i2, i1 + r2)
	d = sqrt((($4 - (a1[k] - b2[k])) ^ 2) + (($5 - (b1[k] + a2[k])) ^ 2) + (($6 - (c1[k] - d2[k])) ^ 2) + (($7 - (d1[k] + c2[k])) ^ 2));
	if (!(d <= mx)) mx = d; a = sqrt(($4 ^ 2) + ($5 ^ 2) + ($6 ^ 2) + ($7 ^ 2)); if (a > am) am = a; n++
} END {
	r = mx / am; ok = (n == 888) && (r <= 1e-8);
	printf "%-24s dirs=%d max|F-(F1+jF2)|/max|F|=%.3e -> %s (<= 1e-8)\n", "excitation superposition", n, r, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/far_p1.csv" "$WORK/far.csv" "$WORK/far_q.csv" || status=1
# 既定 (port #1 に 1 A) と同じ excitation を書いても far.csv はビット一致
cp "$SRC/dipole_ff.peec" "$WORK/"
run dipole_ff.peec
cp "$WORK/far.csv" "$WORK/far_noexc.csv"
sed 's/^end$/excitation = 1 1 0\nend/' "$SRC/dipole_ff.peec" > "$WORK/dipole_ff_exc.peec"
run dipole_ff_exc.peec
if cmp -s "$WORK/far_noexc.csv" "$WORK/far.csv"; then
	printf "%-24s -> OK (excitation = 1 1 は省略時と far.csv が完全一致)\n" "excitation default"
else
	printf "%-24s -> NG (excitation = 1 1 changed far.csv)\n" "excitation default" >&2
	status=1
fi
# 書き間違いは拒否されること : 範囲外のポート、重複、振幅の欠落
nbad=0
for ex in "excitation = 3 1" "excitation = 1 1 0\nexcitation = 1 2" "excitation = 2"; do
	sed "s/^excitation = 2 1 180\$/$ex/" "$SRC/array_dipoles.peec" > "$WORK/array_bad.peec"
	if (cd "$WORK" && "$PEEC" -n 1 array_bad.peec > array_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
done
if [ "$nbad" -eq 3 ]; then
	printf "%-24s -> OK (3/3 malformed inputs rejected)\n" "excitation parser guard"
else
	printf "%-24s -> NG (%d/3 malformed inputs rejected)\n" "excitation parser guard" "$nbad" >&2
	status=1
fi

echo "--- multiple ground planes (orthogonal images)"
# (bg) x = 0 の PEC 面に平行な半波長ダイポール : 鏡像 = 逆相 2 素子アレイ
#      (array_dipoles の x > 0 側の素子の符号反転)。Zin = Z22 - Z21、
#      遠方界は x > 0 で -rE(アレイ)・x < 0 で 0、Prad / Pin はアレイの半分、
#      x = 0 面上の近傍界は -(E, H)(アレイ)
cp "$SRC/dipole_xgp.peec" "$WORK/"
run dipole_xgp.peec
chk "x-plane dipole Rin" "$(getR)" "$zimg_r" 1e-6
chk "x-plane dipole Xin" "$(awk -F, 'NR == 2 {print $4}' "$csv")" "$zimg_x" 1e-6
chk "x-plane dipole Prad" "$(ffval Prad)" "$(awk -v a="$prad_arr" 'BEGIN {printf "%.9e", a / 2}')" 2e-5
chk "x-plane dipole Pin" "$(ffval Pin)" "$(awk -v a="$pin_arr" 'BEGIN {printf "%.9e", a / 2}')" 2e-5
awk -F, 'FILENAME == ARGV[1] && FNR > 1 {k = $2 SUBSEP $3; a[k] = $4; b[k] = $5; c[k] = $6; d[k] = $7; next}
FNR > 1 {
	# 面の手前 = r^_x >= 0 (面上の theta = 0 / 180 と phi = +-90 を含む。コードと同じ閾値)
	k = $2 SUBSEP $3; pr = atan2(0, -1) / 180; rx = sin($2 * pr) * cos($3 * pr);
	m = sqrt(($4 ^ 2) + ($5 ^ 2) + ($6 ^ 2) + ($7 ^ 2)); if (m > am) am = m;
	if (rx >= -1e-12) {
		e = sqrt((($4 + a[k]) ^ 2) + (($5 + b[k]) ^ 2) + (($6 + c[k]) ^ 2) + (($7 + d[k]) ^ 2)); if (!(e <= mx)) mx = e; n1++
	} else {
		if (!(m <= mz)) mz = m; n2++
	}
} END {
	r = mx / am; ok = (n1 == 503) && (n2 == 385) && (r <= 1e-6) && (mz == 0);
	printf "%-24s front=%d back=%d max|F+Farr|/max|F|=%.3e back max=%g -> %s (<= 1e-6, back = 0)\n", "x-plane dipole far", n1, n2, r, mz + 0, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/far_arr.csv" "$WORK/far.csv" || status=1
paste -d, "$WORK/near_arr.csv" "$WORK/near.csv" | awk -F, 'NR > 1 {
	de = 0; dh = 0;
	for (c = 5; c <= 10; c++) de += ($c + $(c + 18)) ^ 2;
	for (c = 11; c <= 16; c++) dh += ($c + $(c + 18)) ^ 2;
	de = sqrt(de); dh = sqrt(dh); if (!(de <= me)) me = de; if (!(dh <= mh)) mh = dh;
	if ($17 > ae) ae = $17; if ($18 > ah) ah = $18;
	t = sqrt(($25 ^ 2) + ($26 ^ 2) + ($27 ^ 2) + ($28 ^ 2)); if (!(t <= mt)) mt = t; n++
} END {
	re = me / ae; rh = mh / ah; rt = mt / ae;
	ok = (n == 4) && (re <= 1e-6) && (rh <= 1e-6) && (rt <= 1e-9);
	printf "%-24s points=%d dE=%.3e dH=%.3e |Etan|/|E|=%.3e -> %s\n", "x-plane dipole near", n, re, rh, rt, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

# (bh) x / y 面のモノポール = z 面のモノポール (座標の回転)。zin.csv は全周波数で
#      一致 (相対 1e-9)。遠方界は z 面が無いので全球の theta を使い、x / y 面の
#      裏 (重み 0) と面上 (台形則の端の重み 1/2) で半空間を積分する。
#      モノポールの最大放射は面上 (x = 0) なので、端の重みを誤ると効率が数 % ずれる
cp "$SRC/monopole_gp.peec" "$WORK/"
run monopole_gp.peec
cp "$csv" "$WORK/zin_monoz.csv"
for ax in x y; do
	if [ "$ax" = x ]; then pa="0.0005 0 0"; pb="0.5 0 0"; else pa="0 0.0005 0"; pb="0 0.5 0"; fi
	sed -e "s/^groundplane = 0\$/groundplane = $ax 0/" -e "s/^node = 1 0 0 0.0005\$/node = 1 $pa/" \
	    -e "s/^wire = 0 0 0.0005 0 0 0.5 /wire = $pa $pb /" "$SRC/monopole_gp.peec" > "$WORK/monopole_${ax}gp.peec"
	run "monopole_${ax}gp.peec"
	paste -d, "$WORK/zin_monoz.csv" "$csv" | awk -F, -v lb="monopole $ax-plane = z" 'NR > 1 {
		e = sqrt((($10 - $3) ^ 2) + (($11 - $4) ^ 2)) / sqrt(($3 ^ 2) + ($4 ^ 2)); if (!(e <= mx)) mx = e; n++
	} END {
		ok = (n == 13) && (mx <= 1e-9);
		printf "%-24s rows=%d max rel diff=%.3e -> %s (<= 1e-9)\n", lb, n, mx, ok ? "OK" : "NG";
		exit ok ? 0 : 1
	}' || status=1
	awk '{sub(/^frequency = .*/, "frequency = 1.4376e8 1.4376e8 0"); print}
	     /^title = /{print "farfield = 36 24"}' "$WORK/monopole_${ax}gp.peec" > "$WORK/monopole_${ax}ff.peec"
	run "monopole_${ax}ff.peec"
	chk "mono $ax-plane D = 2 x dip" "$(awk -v m="$(getD)" -v d="$dd" 'BEGIN{printf "%.6f", m/d}')" 2.0 0.01
	chk "mono $ax-plane ff eff" "$(getEff)" 1.0 0.005
done

# (bi) 3 面のコーナー (x, y, z の鏡像 7 個) : 短い単線の L と C (Grover の平行
#      フィラメント公式の和)。y 面を外した 2 面 (鏡像 3 個) も同じ式で判定する
cp "$SRC/corner_wire.peec" "$WORK/"
run corner_wire.peec
chk "corner3 L (7 images)" "$(getL)" 1.0457789e-8 0.001
awk '{sub(/5.8e7 4$/, "5.8e7 1"); print} /^title = /{print "capacitance = 1"}' \
	"$SRC/corner_wire.peec" > "$WORK/corner_wire_cap.peec"
run corner_wire_cap.peec
chk "corner3 C (2 cells)" "$(getC)" 4.3369546e-13 0.001
sed '/^groundplane = y/d' "$SRC/corner_wire.peec" > "$WORK/corner2_wire.peec"
run corner2_wire.peec
chk "corner2 L (3 images)" "$(getL)" 1.0360212e-8 0.001
sed '/^groundplane = y/d' "$WORK/corner_wire_cap.peec" > "$WORK/corner2_wire_cap.peec"
run corner2_wire_cap.peec
chk "corner2 C (3 images)" "$(getC)" 4.2958581e-13 0.001

# 平行な 2 枚の地板 (stripline_gp.peec の先頭コメント (1) - (4))
# gpser <長さ> <高さ> : 鏡像の級数 g(a) + Σ' ± g(d) (D = 25 mm、a = 10 um)
gpser() {
	awk -v l="$1" -v h="$2" '
		function g(d,   t) {t = l / d; return log(t + sqrt((t * t) + 1)) - sqrt(1 + (1 / (t * t))) + (1 / t)}
		BEGIN {D = 0.025; s = g(1e-5) - g(2 * h); for (k = 1; k <= 20000; k++) s += (2 * g(2 * k * D)) - g((2 * k * D) + (2 * h)) - g((2 * k * D) - (2 * h)); printf "%.12g", s}'
}
cp "$SRC/stripline_gp.peec" "$WORK/"
run stripline_gp.peec
g1=$(gpser 1 0.01)
chk "2 planes L (series)" "$(getL)" "$(awk -v g="$g1" 'BEGIN {printf "%.12g", 2e-7 * g}')" 2e-5
sed -e 's/^title = .*/&\ncapacitance = 1/' -e 's/ 5.8e7 8$/ 5.8e7 1/' -e '/^node = 2/d' -e 's/^port = .*/port = 1 0 50/' "$SRC/stripline_gp.peec" > "$WORK/gp2_cap.peec"
run gp2_cap.peec
chk "2 planes C (series)" "$(getC)" "$(awk -v g="$g1" 'BEGIN {printf "%.12g", 1 / (299792458 ^ 2 * 2e-7 * g)}')" 2e-5
# 単位長さあたり : 長さ 1 m と 2 m の差 (端の効果は等しい)
run stripline_gp.peec; l1=$(getL)
sed -e 's/^node = 2 1 /node = 2 2 /' -e 's/^wire = 0 0 0.01 1 /wire = 0 0 0.01 2 /' "$SRC/stripline_gp.peec" > "$WORK/gp2_long.peec"
run gp2_long.peec
chk "2 planes Z0 (exact)" "$(awk -v a="$l1" -v b="$(getL)" 'BEGIN {printf "%.12g", (b - a) * 299792458}')" "$(awk 'BEGIN {P = 4 * atan2(1, 1); printf "%.12g", 59.9584916 * log(0.05 / (P * 1e-5) * sin(P * 0.4))}')" 5e-4
# (4) 上下の入れ替え、遠い 2 枚目
sed 's/ 0.01$/ 0.015/; s/ 0 0.01 / 0 0.015 /g' "$SRC/stripline_gp.peec" > "$WORK/gp2_flip.peec"
run gp2_flip.peec
chk "2 planes mirror" "$(getL)" "$l1" 2e-5
sed 's/^groundplane = 0.025/groundplane = 1e4/' "$SRC/stripline_gp.peec" > "$WORK/gp2_far.peec"
run gp2_far.peec
chk "2 planes far = 1 plane" "$(getL)" "$(awk 'function g(d,   t) {t = 1 / d; return log(t + sqrt((t * t) + 1)) - sqrt(1 + (1 / (t * t))) + (1 / t)} BEGIN {printf "%.12g", 2e-7 * (g(1e-5) - g(0.02))}')" 2e-5
gpbad=0
for ed in 's/^groundplane = 0.025/groundplane = 0/' 's/^groundplane = 0.025/&\ngroundplane = 0.05/' 's/^groundplane = 0.025/groundplane = 0.009/' \
          's/^node = 2 .*/node = 2 1 0 0.02/; s/1 0 0.01 1e-5/1 0 0.02 1e-5/' 's/^title = .*/&\ncapacitance = 1\nretardation = 1\nfarfield = 6 8/'; do
	sed "$ed" "$SRC/stripline_gp.peec" > "$WORK/gp_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 gp_bad.peec > gp_bad.out 2>&1) && gpbad=1
	grep -q '\*\*\*.*ground' "$WORK/gp_bad.out" || gpbad=1
done
if [ "$gpbad" = 0 ]; then
	printf "%-24s -> OK (5/5 malformed inputs rejected)\n" "2 planes guard"
else
	printf "%-24s -> NG\n" "2 planes guard" >&2
	status=1
fi

# 書き間違いは拒否されること : 同じ位置の 2 面、座標の欠落、
# 面の裏にはみ出す導体
nbad=0
for gpl in "groundplane = z 0" "groundplane = x" "groundplane = x 0.5"; do
	awk -v l="$gpl" '{print} /^groundplane = 0$/{print l}' "$SRC/wire_gp.peec" > "$WORK/gp_bad.peec"
	if (cd "$WORK" && "$PEEC" -n 1 gp_bad.peec > gp_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
done
if [ "$nbad" -eq 3 ]; then
	printf "%-24s -> OK (3/3 malformed inputs rejected)\n" "groundplane parser guard"
else
	printf "%-24s -> NG (%d/3 malformed inputs rejected)\n" "groundplane parser guard" "$nbad" >&2
	status=1
fi

# (bl) 有限の地板 (plate) が無限地板 (鏡像法の平均電位法) に収束すること
getCport() { awk -F, -v tp="$TWOPI" 'NR==2{printf "%.9e", -1/(tp*$2*$4)}' "$csv"; }
cp "$SRC/finite_gp.peec" "$WORK/"
run finite_gp.peec
c80=$(getCport)
chk "finite plate C -> image" "$c80" 4.3091894e-13 0.005
sed -e 's/^plate = .*/plate = -0.02 -0.02 0  0.04 0 0  0 0.04 0  1e-5 5.8e7 8 8/' \
    -e 's/^node = 9 .*/node = 9 -0.02 -0.02 0/' "$SRC/finite_gp.peec" > "$WORK/finite_gp40.peec"
run finite_gp40.peec
awk -v a="$(getCport)" -v b="$c80" -v e=4.3091894e-13 'BEGIN {
	e40 = (a / e) - 1; e80 = (b / e) - 1;
	ok = (e40 < 0) && (e80 < 0) && (-e40 > -2 * e80);
	printf "%-24s err(W=40mm)=%+.4f%% err(W=80mm)=%+.4f%% -> %s (both < 0, |e40| > 2|e80|)\n", "finite plate convergence", e40 * 100, e80 * 100, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

echo "--- round wire cross-section (skin and proximity)"
# (bk) 丸線の断面分割 (10 x 10 格子の円内 80 セル) : 地板の鏡像が往復線の帰路
#      (中心間隔 2.5a)。x = a/delta = 0.3 の低周波漸近 R/R_dc - 1 = x^4 [1/48 + Σ]
#      で表皮効果 (孤立線) と近接効果 (鏡像との差) を分けて判定する
cp "$SRC/wire_prox.peec" "$WORK/"
run wire_prox.peec
cp "$csv" "$WORK/zin_prox_gp.csv"
sed '/^groundplane/d' "$SRC/wire_prox.peec" > "$WORK/wire_prox_iso.peec"
run wire_prox_iso.peec
cp "$csv" "$WORK/zin_prox_iso.csv"
chk "round sub Rdc" "$(getR)" 2.1952406e-3 1e-6
lsub=$(getL)
# zin.csv の 2 行目 (1 Hz = DC 参照) に対する 3 行目の抵抗の増分
rinc() { awk -F, 'NR == 2 {r0 = $3} NR == 3 {printf "%.12e", ($3 / r0) - 1}' "$1"; }
chk "round sub skin c_iso" "$(awk -v a="$(rinc "$WORK/zin_prox_iso.csv")" 'BEGIN {printf "%.9e", a / 0.0081}')" 0.0208333333 0.05
chk "round sub prox c_prox" "$(awk -v g="$(rinc "$WORK/zin_prox_gp.csv")" -v i="$(rinc "$WORK/zin_prox_iso.csv")" \
	'BEGIN {printf "%.9e", (g - i) / 0.0081}')" 0.041128038 0.03
# x = 2 (delta = a/2) の孤立線 : Bessel の厳密解 (ka/2) J0(ka)/J1(ka) の増分
sed -e '/^groundplane/d' -e 's/^frequency = .*/frequency = 1 17469.1696 1/' "$SRC/wire_prox.peec" > "$WORK/wire_prox_x2.peec"
run wire_prox_x2.peec
chk "round sub skin x=2" "$(rinc "$csv")" 0.264642906 0.05
# 内部インダクタンス : 分割しない細線 (表面電流のカーネル) との差 = mu0 l/(8 pi)
sed -e '/^groundplane/d' -e 's/ 5.8e7 4 10$/ 5.8e7 4/' "$SRC/wire_prox.peec" > "$WORK/wire_prox_thin.peec"
run wire_prox_thin.peec
chk "round sub L internal" "$(awk -v a="$lsub" -v b="$(getL)" 'BEGIN {printf "%.9e", a - b}')" 2.0e-8 0.05
# 鏡像 = 実在の帰路 (6 x 6 格子) : 往復線の Zin = 2 x Zin(鏡像) (体積セルの鏡像の番人)
sed 's/ 5.8e7 4 10$/ 5.8e7 4 6/' "$SRC/wire_prox.peec" > "$WORK/wire_prox6.peec"
run wire_prox6.peec
cp "$csv" "$WORK/zin_prox6.csv"
awk '/^groundplane/ {next}
     /^port = / {print "node = 3 0 0 -0.00125"; print "node = 4 0.4 0 -0.00125";
                 print "wire = 0 0 -0.00125 0.4 0 -0.00125 1e-3 5.8e7 4 6";
                 print "resistor = 2 4 1e-12"; print "port = 1 3 50"; next}
     {print}' "$WORK/wire_prox6.peec" > "$WORK/wire_prox_pair.peec"
run wire_prox_pair.peec
paste -d, "$WORK/zin_prox6.csv" "$csv" | awk -F, 'NR > 1 {
	e = sqrt((($10 - (2 * $3)) ^ 2) + (($11 - (2 * $4)) ^ 2)) / sqrt(($10 ^ 2) + ($11 ^ 2)); if (!(e <= mx)) mx = e; n++
} END {
	ok = (n == 2) && (mx <= 1e-6);
	printf "%-24s rows=%d max|Zpair-2Zimg|/|Zpair|=%.3e -> %s (<= 1e-6)\n", "round sub image = pair", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# 断面分割数 0 は拒否
sed 's/ 5.8e7 4 10$/ 5.8e7 4 0/' "$SRC/wire_prox.peec" > "$WORK/wire_prox_bad.peec"
if (cd "$WORK" && "$PEEC" -n 1 wire_prox_bad.peec > wire_prox_bad.out 2>&1); then
	printf "%-24s -> NG (wire with 0 cross-section cells accepted)\n" "round sub parser guard" >&2
	status=1
else
	printf "%-24s -> OK (wire with 0 cross-section cells rejected)\n" "round sub parser guard"
fi

echo "--- near field"
# near.csv の第 n データ行 (1 始まり) から 1 列を取り出す
nfcol() { awk -F, -v r="$2" -v c="$3" 'NR == (r + 1) {printf "%.9e", $c}' "$WORK/$1"; }

# (ai) 正方ループ軸上の磁界 : 有限直線 4 本の Biot-Savart 和
#        H_z(z) = I s^2 / (2 pi (s^2/4 + z^2) sqrt(s^2/2 + z^2))
#      retardation = 0 / capacitance = 0 なので電流は厳密に 1A 一様、
#      場も k = 0 で評価される。解析式を厳密に再現するはずなので許容 0.1%。
hzex() { awk -v s=0.2 -v z="$1" 'BEGIN {
	printf "%.9e", s*s / (2*3.14159265358979324 * ((s*s/4) + z*z) * sqrt((s*s/2) + z*z))}'; }
cp "$SRC/loop_near.peec" "$WORK/"
run loop_near.peec
chk "near loop Hz (z=0.05)" "$(nfcol near.csv 1 15)" "$(hzex 0.05)" 0.001
chk "near loop Hz (z=0.10)" "$(nfcol near.csv 2 15)" "$(hzex 0.10)" 0.001
chk "near loop Hz (z=0.20)" "$(nfcol near.csv 4 15)" "$(hzex 0.20)" 0.001

# (aj) 帯電円板の軸上電界 : 総電荷 Q = I/(j omega) は電荷保存で厳密、
#      導体円板の平衡分布の軸上電界は E_z = Q/(4 pi eps0 (z^2 + a^2))。
#      区分一定基底は縁の電荷集中を下から近似するので z ~ a で +1% 程度
#      上振れし、z >> a では総電荷だけで決まって厳密値に収束する。
ezex() { awk -v a=0.1 -v f=1e6 -v z="$1" 'BEGIN {
	pi = 3.14159265358979324; q = 1 / (2*pi*f);
	printf "%.9e", -q / (4*pi*8.8541878128e-12 * ((z*z) + (a*a)))}'; }
cp "$SRC/disk_near.peec" "$WORK/"
run disk_near.peec
chk "near disk Ez (z=0.1)" "$(nfcol near.csv 1 10)" "$(ezex 0.1)" 0.02
chk "near disk Ez (z=0.5)" "$(nfcol near.csv 5 10)" "$(ezex 0.5)" 0.003

# (ak) 近傍界と遠方界の相互検証 : r = 50 m (= 24 lambda) で |E| = |rE|/r。
#      farfield.c (放射ベクトルの漸近形) と nearfield.c (全項の数値求積) は
#      独立な実装なので、位相規約・幅の規格化・-jwA と -grad phi の打ち消しが
#      すべて揃っていないと一致しない。横成分の補正は 1 + O(1/(kr)^2) = 2e-5。
# frfr <far.csv> <theta[deg]> : |rE| をその方向 (phi = 0) から取る
frfr() { awk -F, -v th="$2" 'NR>1 && (($2+0) == th) && (($3+0) == 0) {
	printf "%.9e", sqrt(($4*$4) + ($5*$5) + ($6*$6) + ($7*$7)); exit}' "$WORK/$1"; }
cp "$SRC/dipole_near.peec" "$WORK/"
run dipole_near.peec
chk "near vs far (theta=90)" "$(nfcol near.csv 1 17)" \
	"$(awk -v m="$(frfr far.csv 90)" 'BEGIN{printf "%.9e", m/50}')" 0.001
chk "near vs far (theta=45)" "$(nfcol near.csv 2 17)" \
	"$(awk -v m="$(frfr far.csv 45)" 'BEGIN{printf "%.9e", m/50}')" 0.001

# (al) 地板上の境界条件 : 完全導体面では接線 E と法線 H が厳密に 0。
#      鏡像の符号 (電流 -I / 電荷 -q + 幾何 z 反転) が正しければ本体項と
#      鏡像項が打ち消す。取り違えると打ち消しでなく 2 倍になるので比は O(1)。
cp "$SRC/gp_near.peec" "$WORK/"
run gp_near.peec
awk -F, 'NR>1 {
	n++;
	et = sqrt(($5*$5) + ($6*$6) + ($7*$7) + ($8*$8));
	hz = sqrt(($15*$15) + ($16*$16));
	re = ($17 > 0) ? (et / $17) : 1; if (re > mre) mre = re;
	rh = ($18 > 0) ? (hz / $18) : 1; if (rh > mrh) mrh = rh;
}
END {
	ok = (n == 2) && (mre <= 1e-12) && (mrh <= 1e-12);
	printf "%-24s points=%d |Etan|/|E|=%.3e |Hz|/|H|=%.3e -> %s\n",
		"near gp boundary", n, mre, mrh, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/near.csv" || status=1

# 長いセルのすぐそばの近傍界 (near_wire.peec の先頭コメント)
# ncchk <label> <tol> <件数> : 標準入力の 1 列目 (相対誤差) の最大
ncchk() {
	awk -v lb="$1" -v tol="$2" -v n0="$3" '{n++; e = $1 + 0; if (e < 0) e = -e; if (!(e <= mx)) mx = e}
		END {ok = (n == n0) && (mx <= tol + 0); printf "%-24s n=%d max err=%.3e -> %s (<= %g)\n", lb, n, mx, ok ? "OK" : "NG", tol; exit ok ? 0 : 1}'
}
# (1) 1 辺 1 セルの長方形ループ (地板の有無)
for g in 0 1; do
	if [ $g = 1 ]; then sed 's/^port/groundplane = -0.01\n&/' "$SRC/near_wire.peec" > "$WORK/nc.peec"; else cp "$SRC/near_wire.peec" "$WORK/nc.peec"; fi
	run nc.peec
	awk -F, -v g=$g 'function seg(x1, y1, x2, y2, zz, s, x, y, z,  l, tx, ty, ax, ay, az, u, rx, ry, r2, f) {
			l = sqrt(((x2 - x1) ^ 2) + ((y2 - y1) ^ 2)); tx = (x2 - x1) / l; ty = (y2 - y1) / l; ax = x - x1; ay = y - y1; az = z - zz;
			u = (ax * tx) + (ay * ty); rx = ax - (u * tx); ry = ay - (u * ty); r2 = (rx ^ 2) + (ry ^ 2) + (az ^ 2); if (r2 < 1e-18) return;
			f = s * ((u / sqrt((u ^ 2) + r2)) + ((l - u) / sqrt(((l - u) ^ 2) + r2))) / (4 * PI * r2);
			hx += f * ty * az; hy -= f * tx * az; hz += f * ((tx * ry) - (ty * rx))}
		function loop(zz, s, x, y, z) {seg(0, 0, 4, 0, zz, s, x, y, z); seg(4, 0, 4, 2, zz, s, x, y, z); seg(4, 2, 0, 2, zz, s, x, y, z); seg(0, 2, 0, 1e-6, zz, s, x, y, z)}
		BEGIN {PI = 4 * atan2(1, 1)}
		NR > 1 {hx = hy = hz = 0; loop(0, 1, $2 + 0, $3 + 0, $4 + 0); if (g) loop(-0.02, -1, $2 + 0, $3 + 0, $4 + 0);
			printf "%.4e\n", sqrt((($11 - hx) ^ 2) + (($13 - hy) ^ 2) + (($15 - hz) ^ 2)) / sqrt((hx ^ 2) + (hy ^ 2) + (hz ^ 2))}' "$WORK/near.csv"
done | ncchk "near close H (loop)" 1e-5 10 || status=1
# (2) 幅 1 cm、長さ 4 m の帯の中心の真上 2 mm。端子は対角の角 (180 度回すと同じ形なので、左右の枝の電流は等しい)。4 つ目は 3 mm 下に地板
for c in 'plate = -2 -0.005 0  4 0 0  0 0.01 0  1e-6 5.8e7 2 1' 'quad = -2 -0.005 0  2 -0.005 0  2 0.005 0  -2 0.005 0  1e-6 5.8e7 2 1' 'plate = -2 -0.005 0  4 0 0  0 0.01 0  1e-3 5.8e7 2 1 2' 'groundplane = -0.003\nquad = -2 -0.005 0  2 -0.005 0  2 0.005 0  -2 0.005 0  1e-6 5.8e7 2 1'; do
	printf 'OpenPEEC 1 0\ntitle = strip\nnode = 1 -2 -0.005 0\nnode = 2 2 0.005 0\n%b\nport = 1 2 50\nnearfield = 0.3 0 0.002  0.3 0 0.002  0 0 0\nfrequency = 1 1 0\nend\n' "$c" > "$WORK/nc.peec"
	run nc.peec
	awk -F, -v c="$c" 'function at(h) {return atan2(0.005, h) / (4 * atan2(1, 1) * 0.01)}
		NR == 2 {t = (c ~ / 1 2$/) ? 5e-4 : 0; q = t / (2 * sqrt(3)); m = 0;
			for (s = -1; s <= 1; s += 2) for (r = -1; r <= 1; r += 2) m += at(0.002 - (s * t / 2) - (r * q)) / 4;
			if (c ~ /^ground/) m -= at(0.008);
			h = ($13 < 0) ? -$13 : $13; printf "%.4e\n", (h / m) - 1}' "$WORK/near.csv"
done | ncchk "near close H (strip)" 1e-3 4 || status=1
# (3) 電界の線積分 = 端子電圧 (Im Zin)。2 本の線は、細線の P が相手の電位を中心で見る (ln d/a) のに対し、線積分は表面までなので ln (d - a)/a との比を掛ける
{
	for x in 0.475 0.51; do
		printf 'OpenPEEC 1 0\ntitle = two wires\ncapacitance = 1\nnode = 1 0 0 0\nnode = 2 0 0.02 0\nwire = 0 0 0 1 0 0 1e-3 5.8e7 20\nwire = 0 0.02 0 1 0.02 0 1e-3 5.8e7 20\nport = 1 2 50\nnearfield = %s 0.001045 0 %s 0.018955 0 0 199 0\nfrequency = 1e5 1e5 0\nend\n' $x $x > "$WORK/nc.peec"
		run nc.peec
		awk -F, 'FNR == 1 {k++; next} k == 1 {v = $4} k == 2 {s += $8 * 9e-5} END {printf "%.4e\n", ((s / v) * log(20) / log(19)) - 1}' "$csv" "$WORK/near.csv"
	done
	for x in '0.02 0.02' '0.0213 0.0187'; do
		printf 'OpenPEEC 1 0\ntitle = parallel plates\ncapacitance = 1\nnode = 1 0 0.02 0\nnode = 2 0 0.02 0.001\nplate = 0 0 0 0.04 0 0 0 0.04 0 1e-5 5.8e7 8 8\nplate = 0 0 0.001 0.04 0 0 0 0.04 0 1e-5 5.8e7 8 8\nport = 1 2 50\nnearfield = %s 1e-5 %s 0.00099 0 0 49\nfrequency = 1e5 1e5 0\nend\n' "$x" "$x" > "$WORK/nc.peec"
		run nc.peec
		awk -F, 'FNR == 1 {k++; next} k == 1 {v = $4} k == 2 {s += $10 * 2e-5} END {printf "%.4e\n", (s / v) - 1}' "$csv" "$WORK/near.csv"
	done
} | ncchk "near close E (voltage)" 2e-3 4 || status=1
# (3b) 線の端を囲む長方形 (x = 0.95 - 1.03、y = 3 - 9 mm) の閉路で ∮ E・dl = 0 (低周波)。軸方向の電界の番人。1 周の ∫|E・dl| に対する比
printf 'OpenPEEC 1 0\ntitle = two wires\ncapacitance = 1\nnode = 1 0 0 0\nnode = 2 0 0.02 0\nwire = 0 0 0 1 0 0 1e-3 5.8e7 20\nwire = 0 0.02 0 1 0.02 0 1e-3 5.8e7 20\nport = 1 2 50\nnearfield = 0.9501 0.003 0 1.0299 0.003 0 399 0 0\nnearfield = 1.03 0.00301 0 1.03 0.00899 0 0 299 0\nnearfield = 0.9501 0.009 0 1.0299 0.009 0 399 0 0\nnearfield = 0.95 0.00301 0 0.95 0.00899 0 0 299 0\nfrequency = 1e5 1e5 0\nend\n' > "$WORK/nc.peec"
run nc.peec
awk -F, 'NR > 1 {n++; v = (n <= 400) ? ($6 * 2e-4) : (n <= 700) ? ($8 * 2e-5) : (n <= 1100) ? (-$6 * 2e-4) : (-$8 * 2e-5); s += v; t += (v < 0) ? -v : v}
	END {printf "%.4e\n", (n == 1400) ? (s / t) : 1}' "$WORK/near.csv" | ncchk "near close E (curl)" 1e-4 1 || status=1
# (4) 遅延ありのダイポール : 線から 3 mm の 2 pi rho H = 枝の電流 (dist.csv)。変位電流は (rho/波長)^2 の桁。
#     basis = 1 は電流が区分線形なので、枝の中心から 1/4 セルずれた点では隣との内挿 (3 : 1) になる
for b in 0 1; do
	sed -e "s/^frequency = .*/frequency = 1.45e8 1.45e8 0\nbasis = $b\ndistribution = 1\nnearfield = 0.003 0 0.109765625  0.003 0 0.109765625  0 0 0\nnearfield = 0 0.003 -0.234640625  0 0.003 -0.234640625  0 0 0\nnearfield = 0.003 0 0.1175703125  0.003 0 0.1175703125  0 0 0/" "$SRC/dipole_halfwave.peec" > "$WORK/nc.peec"
	run nc.peec
	awk -F, -v b=$b 'FNR == 1 {k++; next} k == 1 && $1 == "I" {n++; z[n] = $7 + 0; r[n] = $8; x[n] = $9} k == 2 {
		c = 8 * atan2(1, 1) * 0.003; if (FNR == 3) {hr = -c * $11; hx = -c * $12} else {hr = c * $13; hx = c * $14}
		if ((FNR == 4) && !b) next;
		for (i = 1; i < n; i++) if ((z[i] <= $4 + 1e-9) && ($4 + 1e-9 < z[i+1])) {w = ($4 - z[i]) / (z[i+1] - z[i]); er = hr - (r[i] + (w * (r[i+1] - r[i]))); ex = hx - (x[i] + (w * (x[i+1] - x[i]))); printf "%.4e\n", sqrt((er ^ 2) + (ex ^ 2)) / sqrt((r[i] ^ 2) + (x[i] ^ 2))}}' "$WORK/dist.csv" "$WORK/near.csv"
done > "$WORK/nc_h.txt"
ncchk "near close H (retarded)" 1e-3 5 < "$WORK/nc_h.txt" || status=1

# --- 平面波入射の近傍界 (nearpw.csv = 入射界 + 反射界 + 散乱界)
ETA0=376.730313461770
# (an) 地板上の定在波 : 散乱体は結合しない向き (e^・t^ = 0) なので入射 + 反射の厳密解
#        E_y = 2j E0 sin(kz),  H_x = 2 (E0/eta0) cos(kz)
cp "$SRC/pw_standing.peec" "$WORK/"
run pw_standing.peec
chk "pw standing Ey (l/8)" "$(nfcol nearpw.csv 2 8)" 1.41421356237 0.000001
chk "pw standing Ey (l/4)" "$(nfcol nearpw.csv 3 8)" 2.0 0.000001
chk "pw standing Hx (z=0)" "$(nfcol nearpw.csv 1 11)" "$(awk -v e="$ETA0" 'BEGIN{printf "%.12e", 2/e}')" 0.000001
chk "pw standing Hx (l/2)" "$(nfcol nearpw.csv 5 11)" "$(awk -v e="$ETA0" 'BEGIN{printf "%.12e", -2/e}')" 0.000001

# (bf) 複数の平面波の同時入射。逆向きの 2 波は自由空間の定在波
#      E_z = -2 cos(kx)、H_y = -(2j/η0) sin(kx) (散乱体は e^・t^ = 0 で結合しない)
cp "$SRC/pw_counter.peec" "$WORK/"
run pw_counter.peec
awk -F, -v e="$ETA0" 'NR > 1 {
	PI = atan2(0, -1); k = 2 * PI / 2; x = $2;
	ez = -2 * cos(k * x); hy = -2 * sin(k * x) / e;
	d = sqrt((($9 - ez) ^ 2) + ($10 ^ 2)); if (!(d <= de)) de = d;
	d = sqrt(($13 ^ 2) + (($14 - hy) ^ 2)) * e; if (!(d <= dh)) dh = d;
	n++
} END {
	ok = (n == 3) && (de <= 2e-6) && (dh <= 2e-6);
	printf "%-24s points=%d max|dEz|=%.3e max|dHy|*eta0=%.3e -> %s (<= 2e-6)\n", "pw counter standing wave", n, de, dh, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/nearpw.csv" || status=1
# 重ね合わせ : 2 波の同時入射の Voc と散乱遠方界 = 1 波ずつの実行の和
#   (非対称な折れ曲がりダイポール、2 波目は振幅 0.7・位相 40°)
sed 's/^planewave = .*/planewave = 30 45 1 1.0\nplanewave = 120 255 2 0.7 40/' "$SRC/bent_pw.peec" > "$WORK/pw_two.peec"
run pw_two.peec
cp "$WORK/pw.csv" "$WORK/pw_two.csv"
cp "$WORK/farpw.csv" "$WORK/farpw_two.csv"
sed 's/^planewave = .*/planewave = 30 45 1 1.0/' "$SRC/bent_pw.peec" > "$WORK/pw_w1.peec"
run pw_w1.peec
cp "$WORK/pw.csv" "$WORK/pw_w1.csv"
cp "$WORK/farpw.csv" "$WORK/farpw_w1.csv"
sed 's/^planewave = .*/planewave = 120 255 2 0.7 40/' "$SRC/bent_pw.peec" > "$WORK/pw_w2.peec"
run pw_w2.peec
paste -d, "$WORK/pw_two.csv" "$WORK/pw_w1.csv" "$WORK/pw.csv" | awk -F, 'NR > 1 {
	er = $10 + $17; ei = $11 + $18;
	d = sqrt((($3 - er) ^ 2) + (($4 - ei) ^ 2)) / sqrt((er * er) + (ei * ei)); if (!(d <= mx)) mx = d; n++
} END {
	ok = (n == 1) && (mx <= 1e-9);
	printf "%-24s rel.diff=%.3e -> %s (<= 1e-9)\n", "pw superposition (Voc)", mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# farpw.csv の RCS 列は 1 波目の振幅で規格化するので、電界 rE_s (4 成分) で比べる
paste -d, "$WORK/farpw_two.csv" "$WORK/farpw_w1.csv" "$WORK/farpw.csv" | awk -F, 'NR > 1 {
	d = 0; a = 0;
	for (c = 4; c <= 7; c++) {x = $c - ($(c + 9) + $(c + 18)); d += x * x; a += $c * $c}
	d = sqrt(d); a = sqrt(a); if (!(d <= mx)) mx = d; if (a > am) am = a; n++
} END {
	r = mx / am; ok = (n == 888) && (r <= 1e-8);
	printf "%-24s dirs=%d max|dF|/max|F|=%.3e -> %s (<= 1e-8)\n", "pw superposition (farpw)", n, r, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# 地板あり : 入射波ごとに反射波が付くこと (λ/4 モノポール、2 波)
sed -e 's/^frequency = .*/frequency = 1.4376e8 1.4376e8 0/' \
    -e 's/^title = .*/title = monopole, two plane waves\nplanewave = 60 0 1 1.0\nplanewave = 30 90 1 0.5 -60/' \
    "$SRC/monopole_gp.peec" > "$WORK/mono_two.peec"
run mono_two.peec
cp "$WORK/pw.csv" "$WORK/pw_mono_two.csv"
sed '/^planewave = 30 90 1 0.5 -60$/d' "$WORK/mono_two.peec" > "$WORK/mono_w1.peec"
run mono_w1.peec
cp "$WORK/pw.csv" "$WORK/pw_mono_w1.csv"
sed '/^planewave = 60 0 1 1.0$/d' "$WORK/mono_two.peec" > "$WORK/mono_w2.peec"
run mono_w2.peec
paste -d, "$WORK/pw_mono_two.csv" "$WORK/pw_mono_w1.csv" "$WORK/pw.csv" | awk -F, 'NR > 1 {
	er = $10 + $17; ei = $11 + $18;
	d = sqrt((($3 - er) ^ 2) + (($4 - ei) ^ 2)) / sqrt((er * er) + (ei * ei)); if (!(d <= mx)) mx = d; n++
} END {
	ok = (n == 1) && (mx <= 1e-9);
	printf "%-24s rel.diff=%.3e -> %s (<= 1e-9)\n", "pw superposition (gp)", mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# 上限 (PW_MAX = 8 行) を超える planewave は拒否
awk '/^planewave/ {if (!done) {for (i = 0; i < 9; i++) print "planewave = 90 0 1 1.0"; done = 1} next} {print}' "$SRC/pw_counter.peec" > "$WORK/pw_bad.peec"
if (cd "$WORK" && "$PEEC" -n 1 pw_bad.peec > pw_bad.out 2>&1); then
	printf "%-24s -> NG (9 planewave lines must be rejected)\n" "planewave count guard" >&2
	status=1
else
	printf "%-24s -> OK (9 planewave lines rejected)\n" "planewave count guard"
fi

# (ao) 閉ループの磁界遮蔽 : 中心で H_tot/H_inc = 1 - j w mu0 G A/(R + j w L)
#      (ファラデー + Grover の L + Biot-Savart の中心磁界 G = 2 sqrt(2)/(pi s))
cp "$SRC/loop_shield.peec" "$WORK/"
run loop_shield.peec
chk "loop shield |Htot/Hinc|" \
	"$(awk -F, -v e="$ETA0" 'NR==2 {printf "%.9e", sqrt($15*$15 + $16*$16) * e}' "$WORK/nearpw.csv")" \
	"$(awk 'BEGIN {
		pi = 3.14159265358979324; s = 0.2; w = 2*pi*1e6; mu0 = 4*pi*1e-7;
		g = 2*sqrt(2)/(pi*s); a = w*mu0*g*s*s; b = w*7.24689e-7; r = 4.3906e-3 + 1e-6;
		d = r*r + b*b; re = 1 - a*b/d; im = -a*r/d;
		printf "%.9e", sqrt(re*re + im*im)}')" 0.005

# (ap) 補償定理 : ポートを R_L で閉じた系の場 = 開放時の場 - I_L x (ポート 1 A 励振の場)
#      I_L = Voc/(Zin + R_L)。入射界は打ち消し合い、平面波経路の誘起電流・電荷を
#      解析解で検証済みのポート経路と突き合わせる (厳密な恒等式)。
cp "$SRC/dipole_pw_near.peec" "$WORK/"
run dipole_pw_near.peec
cp "$WORK/pw.csv" "$WORK/cmp_pw.csv"
cp "$csv" "$WORK/cmp_zin.csv"
cp "$WORK/near.csv" "$WORK/cmp_near.csv"
cp "$WORK/nearpw.csv" "$WORK/cmp_nearpw.csv"
sed 's/^planewave = .*/&\nresistor = 1 2 50/' "$SRC/dipole_pw_near.peec" > "$WORK/dipole_pw_load.peec"
run dipole_pw_load.peec
awk -F, -v RL=50 '
FILENAME ~ /cmp_pw.csv$/     && FNR == 2 {vr = $3; vi = $4}
FILENAME ~ /cmp_zin.csv$/    && FNR == 2 {zr = $3 + RL; zi = $4}
FILENAME ~ /cmp_near.csv$/   && FNR > 1  {for (c = 5; c <= 16; c++) P[FNR, c] = $c}
FILENAME ~ /cmp_nearpw.csv$/ && FNR > 1  {for (c = 5; c <= 16; c++) W[FNR, c] = $c}
FILENAME ~ /\/nearpw.csv$/   && FNR > 1  {for (c = 5; c <= 16; c++) B[FNR, c] = $c; nr = FNR}
END {
	d = zr*zr + zi*zi; ir = (vr*zr + vi*zi)/d; ii = (vi*zr - vr*zi)/d;
	for (n = 2; n <= nr; n++) {
		for (c = 5; c <= 15; c += 2) {
			er = W[n, c]   - (ir*P[n, c]   - ii*P[n, c+1]);
			ei = W[n, c+1] - (ir*P[n, c+1] + ii*P[n, c]);
			dr = B[n, c] - er; di = B[n, c+1] - ei;
			e = sqrt(dr*dr + di*di); if (e > mx) mx = e;
			m = sqrt(B[n, c]^2 + B[n, c+1]^2); if (m > mb) mb = m;
		}
	}
	rel = (mb > 0) ? (mx / mb) : 1;
	ok = (nr == 3) && (rel <= 1e-6);
	printf "%-24s points=%d max|resid|/max|F|=%.3e -> %s\n",
		"pw compensation", nr - 1, rel, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/cmp_pw.csv" "$WORK/cmp_zin.csv" "$WORK/cmp_near.csv" "$WORK/cmp_nearpw.csv" "$WORK/nearpw.csv" || status=1

# (aq) 地板上の境界条件 (全界) : 斜め入射の平面波でも入射 + 反射と散乱 + 鏡像が
#      それぞれ地板面で接線 E と法線 H を打ち消す
awk '{print} /^title = /{print "planewave = 60 30 1 1.0"}' "$SRC/gp_near.peec" > "$WORK/gp_near_pw.peec"
run gp_near_pw.peec
awk -F, 'NR>1 {
	n++;
	et = sqrt(($5*$5) + ($6*$6) + ($7*$7) + ($8*$8));
	hz = sqrt(($15*$15) + ($16*$16));
	re = ($17 > 0) ? (et / $17) : 1; if (re > mre) mre = re;
	rh = ($18 > 0) ? (hz / $18) : 1; if (rh > mrh) mrh = rh;
}
END {
	ok = (n == 2) && (mre <= 1e-12) && (mrh <= 1e-12);
	printf "%-24s points=%d |Etan|/|E|=%.3e |Hz|/|H|=%.3e -> %s\n",
		"nearpw gp boundary", n, mre, mrh, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/nearpw.csv" || status=1

echo "--- close skew wires, cell order, reciprocity of wide cells, bodies on the ground plane"
# 以前の版では計算が止まる / NaN になる入力を含むので、前の結果を消してから走らせる
grun() {
	rm -f "$csv" "$WORK/pw.csv" "$WORK/far.csv" "$WORK/near.csv" "$WORK/peec.cir" "$log"
	if ! run "$1" 2> /dev/null; then
		echo "*** $1 : no result" >&2
		status=1
		: > "$csv"
	fi
}
# zsame <label> <zin.csv A> <zin.csv B> <倍率> <tol> <点数> : Z_A = 倍率 x Z_B
zsame() {
	awk -F, -v lb="$1" -v fac="$4" -v tol="$5" -v np="$6" '
	FNR == 1 {next}
	!(($3 $4) ~ /^[-+.0-9e]+$/) {bad = 1}               # nan / inf (mawk は比較をすり抜ける)
	NR == FNR {r[FNR] = $3 + 0; x[FNR] = $4 + 0; next}
	(FNR in r) {
		n++; a = fac * $3; b = fac * $4;
		e = sqrt(((r[FNR] - a) * (r[FNR] - a)) + ((x[FNR] - b) * (x[FNR] - b))) / sqrt((a * a) + (b * b));
		if (!(e <= mx)) mx = e
	}
	END {
		ok = (n == np) && !bad && (mx <= tol);
		printf "%-24s points=%d max rel.diff=%.3e -> %s (<= %g)\n", lb, n, mx, ok ? "OK" : "NG", tol;
		exit ok ? 0 : 1
	}' "$2" "$3" || status=1
}

# (1) セルの順序 : 断面分割した bar と分割しない wire を入れ替えても Zin は同じ
#     (以前は分割した導体を先に書くと 0/0 = NaN)
for ret in 0 1; do
	for ord in 1 2; do
		awk -v o="$ord" -v ret="$ret" 'BEGIN {
			a = "bar = 0 0 0 0.2 0 0 0.004 1e-3 5.8e7 8 2 2"; b = "wire = 0 0 0.01 0.2 0 0.01 5e-4 5.8e7 8";
			print "OpenPEEC 1 0"; print (o == 1) ? a : b; print (o == 1) ? b : a;
			print "node = 1 0 0 0\nnode = 2 0.2 0 0\nnode = 3 0 0 0.01\nnode = 4 0.2 0 0.01\nresistor = 2 4 1e-9";
			print "capacitance = " ret "\nretardation = " ret "\nport = 1 3 50\nfrequency = 1e6 1e8 1\nend"
		}' > "$WORK/ord$ord.peec"
		grun "ord$ord.peec"
		cp "$csv" "$WORK/ord$ord.csv"
	done
	zsame "cell order (ret=$ret)" "$WORK/ord1.csv" "$WORK/ord2.csv" 1 1e-9 2
done

# 地板のセルが間隔に対して粗いときの警告 : 高さ 1 mm の丸線 (a = 0.1 mm) の L' = 2e-7 ln(2h/a)。地板の幅方向のセルが
# 1.3 mm なら 2 % 以内で警告なし、20 mm だと帰りの電流が線の下に集まれず 1.3 倍を超えるので警告が出る。
# 分割のそろった板の対 (間隔はセルの 0.01 倍) は警告なし、7 分割と 8 分割は警告あり
mwgeo() {	# $1 = plate / quad  $2 = 地板の幅方向の分割
	if [ "$1" = plate ]; then echo "plate = 0 -.03 0 .04 0 0 0 .06 0 1e-9 5.8e7 1 $2"
	else echo "quad = 0 -.03 0 .04 -.03 0 .04 .03 0 0 .03 0 1e-9 5.8e7 1 $2"; fi
	awk -v n="$2" 'BEGIN { for (k = 0; k < 2; k++) for (i = 0; i <= n; i++) {
		printf "node = %d %g %.12g 0\n", 1500 + (1000 * k) + i, 0.04 * k, -0.03 + (0.06 * i / n);
		if (i > 0) printf "resistor = %d %d 1e-9\n", 1500 + (1000 * k), 1500 + (1000 * k) + i } }'
}
mwbad=0
for m in plate_45 plate_3 quad_45 quad_3; do
	{ printf 'OpenPEEC 1 0\n'; mwgeo "${m%_*}" "${m#*_}"
	printf 'wire = 0 0 1e-3 .04 0 1e-3 1e-4 5.8e7 1\nnode = 1 0 0 1e-3\nnode = 2 .04 0 1e-3\nresistor = 2 2500 1e-9\nport = 1 1500 50\nfrequency = 1e12 1e12 0\nend\n'; } > "$WORK/mw.peec"
	run mw.peec
	mww=0; grep -q 'too coarse for the gap' "$log" && mww=1
	awk -F, -v w="$mww" -v m="$m" 'NR == 2 { r = $4 / (2 * 3.14159265358979 * 1e12 * 0.04) / (2e-7 * log(20)); fine = (m ~ /_45$/);
		ok = fine ? ((w == 0) && (r > 0.98) && (r < 1.02)) : ((w == 1) && (r > 1.3)); printf "  %s : L/theory = %.4f, warning = %d\n", m, r, w; exit ok ? 0 : 1 }' "$csv" || mwbad=1
done
for n in 8 7; do
	printf 'OpenPEEC 1 0\nplate = 0 0 0 .04 0 0 0 .04 0 1e-6 5.8e7 8 8\nplate = 0 0 5e-5 .04 0 0 0 .04 0 1e-6 5.8e7 8 %d\nnode = 1 0 0 0\nnode = 2 .04 0 0\nnode = 3 0 0 5e-5\nresistor = 1 3 1\nport = 1 2 50\nfrequency = 1e6 1e6 0\nend\n' "$n" > "$WORK/mw.peec"
	run mw.peec
	mww=0; grep -q 'too coarse for the gap' "$log" && mww=1
	[ "$mww" -eq $((8 - n)) ] || mwbad=1
done
if [ "$mwbad" -eq 0 ]; then
	printf "%-24s -> OK (fine plane within 2%% of theory and quiet; coarse or shifted cells warned)\n" "coarse mesh warning"
else
	printf "%-24s -> NG\n" "coarse mesh warning" >&2
	status=1
fi

# (2) 平行からわずかに外れた線 : skew_lines.peec の先頭コメント。δ = 0 (閉形式) に連続
for ret in 0 1; do
	sed "s/^title.*/&\ncapacitance = $ret\nretardation = $ret/" "$SRC/skew_lines.peec" > "$WORK/skew.peec"
	sed 's/0\.0020001/0.002/' "$WORK/skew.peec" > "$WORK/skew_par.peec"
	grun skew_par.peec
	cp "$csv" "$WORK/skew_par.csv"
	grun skew.peec
	zsame "skew -> parallel (ret=$ret)" "$csv" "$WORK/skew_par.csv" 1 1e-4 1
done
# 開いた線 (δ = 1 mm) : 一様な電流の L は長さ方向の分割数に依らない (二重積分の加法性)
sed 's/0\.0020001/0.003/' "$SRC/skew_lines.peec" > "$WORK/skew_1.peec"
sed 's/ 0 1$/ 0 40/' "$WORK/skew_1.peec" > "$WORK/skew_40.peec"
grun skew_40.peec
cp "$csv" "$WORK/skew_40.csv"
grun skew_1.peec
zsame "skew L (ndiv 1 = 40)" "$csv" "$WORK/skew_40.csv" 1 1e-6 1
# 地板の上の傾いた線 : L = (μ0/4π) [I_self - (t・t_m) I(線, 鏡像)]。鏡像との二重積分は awk で求める
# (内側は閉形式、外側は 4000 分割の Simpson)
printf 'OpenPEEC 1 0\ngroundplane = 0\nwire = 0 0 0.0005 0.1 0 0.001 0.0001 0 1\nnode = 1 0 0 0.0005\nnode = 2 0.1 0 0.001\nport = 1 2 50\nfrequency = 1e6 1e6 0\nend\n' > "$WORK/skew_gp.peec"
skgp=$(awk 'function ash(x) {return (x < 0) ? -log(-x + sqrt((x * x) + 1)) : log(x + sqrt((x * x) + 1))}
	BEGIN {
		a = 1e-4; dz = 5e-4; l = sqrt(0.01 + (dz * dz)); tx = 0.1 / l; tz = dz / l; n = 4000;
		for (i = 0; i <= n; i++) {
			s = l * i / n; ex = s * tx; ez = 1e-3 + (s * tz);
			u = (ex * tx) - (ez * tz); d = sqrt((ex * ex) + (ez * ez) - (u * u) + (a * a));
			f = ash((l - u) / d) + ash(u / d);
			w = ((i == 0) || (i == n)) ? 1 : ((i % 2) ? 4 : 2);
			sum += w * f
		}
		m = sum * l / (3 * n);
		printf "%.10e", 1e-7 * ((2 * ((l * ash(l / a)) - sqrt((l * l) + (a * a)) + a)) - (((tx * tx) - (tz * tz)) * m))
	}')
grun skew_gp.peec
chk "sloping wire on gp L" "$(getL)" "$skgp" 1e-6
sed 's/^groundplane.*/&\ncapacitance = 1\nretardation = 1/' "$WORK/skew_gp.peec" > "$WORK/skew_gpr.peec"
grun skew_gpr.peec
chk "sloping wire on gp (ret)" "$(getL)" "$skgp" 1e-5

# (3) basis = 1 の光学定理 : 無損失・ポート開放のアンテナは吸収しない (σ_abs = 0)。前方振幅にも
#     傾斜関数の電流が要る。残差は σ_scat の球面求積と閉形式の打ち切り
printf 'OpenPEEC 1 0\nnode = 1 0 0 0\nnode = 2 0 0 0.01\nwire = 0 0 -0.25 0 0 0 0.001 0 4\nwire = 0 0 0 0 0 0.25 0.001 0 4\nport = 1 0 50\ncapacitance = 1\nretardation = 1\nbasis = 1\nfarfield = 24 8\nplanewave = 40 0 1 1\nfrequency = 6e8 6e8 0\nend\n' > "$WORK/opt_b1.peec"
grun opt_b1.peec
awk '/sigma_scat/ {for (i = 1; i <= NF; i++) {if ($i == "sigma_scat") s = $(i + 2); if ($i == "sigma_abs") a = $(i + 2)}; n++}
	END {r = a / s; if (r < 0) r = -r; ok = (n == 1) && (r <= 1e-3);
		printf "%-24s |sigma_abs|/sigma_scat=%.3e -> %s (<= 1e-3)\n", "basis=1 lossless", r, ok ? "OK" : "NG"; exit ok ? 0 : 1}' "$log" || status=1

# (4) 相反 Voc = -E0 (e^・l_eff) : 幅のあるセル (リボン・体積セル・ブリック) と地板の鏡像、basis = 1。
#     1 波長あたり数セルの粗い格子でも離散化した系で厳密に成り立つ
# rcp <label> <形状の行 (\n 区切り)>
rcp() {
	rcbad=0; rcmx=0
	for pol in 1 2; do
		printf "OpenPEEC 1 0\ncapacitance = 1\nretardation = 1\nfarfield = 3 9\nplanewave = 60 40 $pol 1\nport = 1 2 50\n$2\nend\n" > "$WORK/rcp.peec"
		grun rcp.peec
		rcv=$(awk -F, -v pol="$pol" 'NR == FNR {if ((FNR > 1) && (($2 + 0) == 60) && (($3 + 0) == 40)) {f = $1; a = (pol == 1) ? $4 : $6; b = (pol == 1) ? $5 : $7; g = 1}; next}
			(FNR == 2) && g {
				c = 2.99792458e8; k = 2 * c / f / (4 * atan2(0, -1) * 1e-7 * c);
				u = $3 - (k * b); v = $4 + (k * a);
				printf "%.3e", sqrt(((u * u) + (v * v)) / (((a * a) + (b * b)) * k * k)); d = 1
			}
			END {if (!d) printf "1"}' "$WORK/far.csv" "$WORK/pw.csv")
		rcmx=$(awk -v a="$rcmx" -v b="$rcv" 'BEGIN {print (b > a) ? b : a}')
	done
	awk -v lb="$1" -v e="$rcmx" 'BEGIN {ok = (e <= 1e-7); printf "%-24s rel.diff=%.3e -> %s (<= 1e-7)\n", lb, e, ok ? "OK" : "NG"; exit ok ? 0 : 1}' || status=1
}
rcn='node = 1 0 0 0\nnode = 2 0.03 0.02 0\nfrequency = 1e10 1e10 0'
rcp "recip plate 3x2" "$rcn\nplate = 0 0 0 0.03 0 0 0 0.02 0 1e-4 0 3 2"
rcp "recip plate 2 layers" "$rcn\nplate = 0 0 0 0.03 0 0 0 0.02 0 1e-4 5.8e7 3 2 2"
rcp "recip tilted plate + gp" "node = 1 0 0 0.002\nnode = 2 0.03 0.016 0.014\nfrequency = 1e10 1e10 0\ngroundplane = 0\nplate = 0 0 0.002 0.03 0 0 0 0.016 0.012 1e-4 0 3 2"
rcp "recip bar 3x1 cells" "node = 1 0 0 0\nnode = 2 0.03 0 0\nfrequency = 1e10 1e10 0\nbar = 0 0 0 0.03 0 0 0.012 1e-3 5.8e7 4 3 1"
rcp "recip plate + brick" "$rcn\nplate = 0 0 0 0.03 0 0 0 0.02 0 1e-4 0 3 2\ndielectric = 0 0 0 0.03 0 0 0 0.02 0 0.004 3 3 1 1"

# (5) 地板に載ったブリック : gp_brick.peec の先頭コメント。鏡像を陽に置いた構造の Zin の 1/2
# gpf <平面側の追加行の sed 式> : 地板あり (gpb.peec) と、上下対称に 2 倍した地板なし (gpb_full.peec) を作る
gpf() {
	sed -e "$1" "$SRC/gp_brick.peec" > "$WORK/gpb.peec"
	sed -e '/^groundplane/d' -e 's/^plate = \(.*\) 0\.002 0\.004 0 0 \(.*\)/plate = \1 0.002 0.004 0 0 \2\nplate = \1 -0.002 0.004 0 0 \2/' \
		-e 's/^dielectric.*/dielectric = 0 0 -0.002 0.012 0 0 0 0.012 0 0.004 4 3 3 4\nnode = 2 0.004 0.004 -0.002/' \
		-e 's/^port = 1 0/port = 1 2/' -e 's/^farfield = 3 /farfield = 6 /' "$WORK/gpb.peec" > "$WORK/gpb_full.peec"
	grun gpb_full.peec
	cp "$csv" "$WORK/gpb_full.csv"
}
gpf ''
grun gpb.peec
zsame "brick on gp = mirror" "$csv" "$WORK/gpb_full.csv" 0.5 1e-6 1
cp "$csv" "$WORK/gpb.csv"
sed 's/^capacitance.*/&\ncompression = 1/' "$WORK/gpb.peec" > "$WORK/gpb_c.peec"
grun gpb_c.peec
zsame "brick on gp (compressed)" "$csv" "$WORK/gpb_full.csv" 0.5 1e-6 1
# 面上の点に付けた節点番号は接地した節点になる (ポートの帰路・素子の端に使える)
sed 's/^port.*/node = 7 0.004 0.004 0\nnode = 8 0 0 0\nresistor = 8 0 3\nport = 1 7 50/' "$WORK/gpb.peec" > "$WORK/gpb_n.peec"
grun gpb_n.peec
zsame "node number on gp" "$csv" "$WORK/gpb.csv" 1 1e-12 1
# 面内に寝た導体板は地板の一部 (前は特異)。その上の節点番号も地板につながる
sed 's/^port.*/plate = 0 0 0 0.012 0 0 0 0.012 0 1e-5 5.8e7 3 3\nnode = 7 0.004 0.004 0\nport = 1 7 50/' "$WORK/gpb.peec" > "$WORK/gpb_p.peec"
grun gpb_p.peec
zsame "plate in the gp plane" "$csv" "$WORK/gpb.csv" 1 1e-12 1
# 遅延あり + 遠方界 (上半球) + 近傍界
gpf 's/^frequency.*/frequency = 1.5e10 1.5e10 0\nretardation = 1\nfarfield = 3 5\nnearfield = 0.001 0.003 0.001 0.011 0.007 0.005 1 1 1/'
cp "$WORK/far.csv" "$WORK/gpb_ffar.csv"
cp "$WORK/near.csv" "$WORK/gpb_fnear.csv"
grun gpb.peec
zsame "brick on gp (retarded)" "$csv" "$WORK/gpb_full.csv" 0.5 1e-6 1
# 遠方界は (θ, φ)、近傍界は座標をキーにして複素成分を比べる
for q in "far 2 3 3 4 7 20" "near 2 4 4 5 16 8"; do
	set -- $q
	awk -F, -v lb="brick on gp $1 field" -v k1="$2" -v k2="$3" -v c1="$5" -v c2="$6" -v np="$7" '
	FNR == 1 {next}
	{key = ""; for (i = k1; i <= k2; i++) key = key ":" ($i + 0)}
	NR == FNR {for (i = c1; i <= c2; i++) v[key, i] = $i + 0; next}
	{
		n++; d = 0; s = 0;
		for (i = c1; i <= c2; i++) {if (!((key, i) in v)) {n = -99; break}; e = $i - v[key, i]; g = (lb ~ /near/) && (i >= c1 + 6) ? 377 : 1; d += e * e * g * g; s += $i * $i * g * g}
		sd += d; ss += s
	}
	END {mx = sqrt(sd / ss); ok = (n == np) && (mx <= 1e-6);
		printf "%-24s points=%d rms diff=%.3e -> %s (<= 1e-6)\n", lb, n, mx, ok ? "OK" : "NG"; exit ok ? 0 : 1}' \
		"$WORK/gpb_f$1.csv" "$WORK/$1.csv" || status=1
done

# 直交する 2 面 (x = 0、z = 0) の隅 : 4 個の鏡像を陽に置く (対角の板どうしを結ぶと Zin は同じ)。
# 同じ構造を任意に回した斜めの 2 面とも一致する
sed 's/^groundplane.*/groundplane = x 0\ngroundplane = z 0/; s/3 3 2$/3 3 1/' "$SRC/gp_brick.peec" > "$WORK/gpc.peec"
awk 'BEGIN {
	print "OpenPEEC 1 0\ncapacitance = 1\nfrequency = 1e6 1e6 0\ndielectric = -0.012 0 -0.002 0.024 0 0 0 0.012 0 0.004 4 6 3 2";
	for (i = 0; i < 4; i++) {
		sx = ((i == 0) || (i == 3)) ? 1 : -1; sz = (i < 2) ? 1 : -1;
		printf "plate = %g 0.004 %g 0.004 0 0 0 0.004 0 1e-5 5.8e7 1 1\nnode = %d %g 0.004 %g\n", (sx > 0) ? 0.004 : -0.008, 0.002 * sz, i + 1, 0.004 * sx, 0.002 * sz
	}
	print "resistor = 1 3 1e-3\nresistor = 2 4 1e-3\nport = 1 2 50\nend"
}' > "$WORK/gpc_full.peec"
grun gpc_full.peec
cp "$csv" "$WORK/gpc_full.csv"
grun gpc.peec
zsame "brick in a gp corner" "$csv" "$WORK/gpc_full.csv" 1 1e-5 1
cp "$csv" "$WORK/gpc.csv"
awk 'function rot(x, y, z) {
		# z 軸の周りに 0.7、続けて x 軸の周りに 0.4 rad
		rx = (cos(0.7) * x) - (sin(0.7) * y); u = (sin(0.7) * x) + (cos(0.7) * y);
		ry = (cos(0.4) * u) - (sin(0.4) * z); rz = (sin(0.4) * u) + (cos(0.4) * z);
		return sprintf("%.16g %.16g %.16g", rx, ry, rz)
	}
	/^groundplane = x/ {print "groundplane = normal " rot(1, 0, 0) " 0"; next}
	/^groundplane = z/ {print "groundplane = normal " rot(0, 0, 1) " 0"; next}
	/^(plate|dielectric)/ {
		s = $1 " = " rot($3, $4, $5) " " rot($6, $7, $8) " " rot($9, $10, $11);
		for (i = 12; i <= NF; i++) s = s " " $i; print s; next
	}
	/^node/ {print "node = " $3 " " rot($4, $5, $6); next}
	{print}' "$WORK/gpc.peec" > "$WORK/gpo.peec"
grun gpo.peec
zsame "brick on oblique gps" "$csv" "$WORK/gpc.csv" 1 1e-6 1

# 平行な 2 面の間 (遅延あり) : 板と同じ底面の 1 層のブリックの過剰容量 ΔC = (εr - 1) ε0 A/d。
# 下の面に載せた場合と、上下を入れ替えて 2 枚目の面に付けた場合
for side in lower upper; do
	for er in 4 1; do
		z0=0; [ $side = upper ] && z0=0.001
		printf "OpenPEEC 1 0\ncapacitance = 1\nretardation = 1\ngroundplane = z 0\ngroundplane = z 0.002\nplate = 0 0 0.001 0.004 0 0 0 0.004 0 1e-5 0 2 2\ndielectric = 0 0 $z0 0.004 0 0 0 0.004 0 0.001 $er 2 2 1\nnode = 1 0 0 0.001\nport = 1 0 50\nfrequency = 1e6 1e6 0\nend\n" > "$WORK/gpp.peec"
		grun gpp.peec
		cp "$csv" "$WORK/gpp_$er.csv"
	done
	chk "brick on $side gp dC" "$(awk -F, 'FNR == 2 {c = -1 / (2 * 4 * atan2(0, -1) / 4 * $2 * $4); s = (NR == 2) ? c : (s - c)} END {printf "%.9e", s}' "$WORK/gpp_4.csv" "$WORK/gpp_1.csv")" \
		"$(awk 'BEGIN {printf "%.9e", 3 * 1.6e-5 / 1e-3 / (299792458 * 299792458 * 4 * atan2(0, -1) * 1e-7)}')" 1e-5
done

# SPICE 出力 : peec.cir の R / L / C / K を集中定数に読み戻した回路の Zin が元と一致
sed 's/^frequency.*/frequency = 1e6 1e10 2\nspice = 1/' "$SRC/gp_brick.peec" > "$WORK/gpb_s.peec"
grun gpb_s.peec
cp "$csv" "$WORK/gpb_s.csv"
awk 'function nd(s) {return (s == "0") ? 0 : ((s ~ /^X/) ? 100000 : 0) + substr(s, 2)}
	BEGIN {print "OpenPEEC 1 0"}
	/^R/ {print "resistor = " nd($2) " " nd($3) " " $4}
	/^C/ {print "capacitor = " nd($2) " " nd($3) " " $4}
	/^L/ {print "inductor = " $1 " " nd($2) " " nd($3) " " $4}
	/^K/ {print "mutual = " $2 " " $3 " " $4}
	END {print "port = 1 0 50\nfrequency = 1e6 1e10 2\nend"}' "$WORK/peec.cir" > "$WORK/gpb_r.peec"
grun gpb_r.peec
zsame "brick on gp (spice)" "$csv" "$WORK/gpb_s.csv" 1 1e-6 3
# 導体と節点を共有するブリック : εr -> 1 で導体だけの Zin に戻る (地板の上のパッチと、ブリックを貫く線)。
# 導体の電荷をブリックの大きなセルにもばらまくと 2 倍ずれ、線では分割するほど外れる
v1='groundplane = 0\nplate = .004 .004 .002 .004 0 0 0 .004 0 1e-5 5.8e7 2 2\nnode = 1 .004 .004 .002'
v2='wire = 0 0 1e-3 0 0 .041 1e-4 0 8\nnode = 1 0 0 1e-3'
d1='dielectric = 0 0 0 .012 0 0 0 .012 0 .002 1.0000001 6 6 2'
d2='dielectric = -.005 -.005 1e-3 .01 0 0 0 .01 0 .04 1.0000001 2 2 8'
brx() {
	printf 'OpenPEEC 1 0\ncapacitance = 1\n%b\nport = 1 0 50\nfrequency = 1e4 1e8 1\nend\n' "$1" > "$WORK/brx.peec"
	run brx.peec 2> /dev/null
	awk -F, 'NR > 1 { printf "%s ", $4 }' "$csv"
}
echo "$(brx "$v1") $(brx "$v2") $(brx "$v1\n$d1") $(brx "$v2\n$d2") $(brx "$v1\n$d1\ncompression = 1 1e-9") $(brx "$v2\n$d2\ncompression = 1 1e-9")" | awk '{ n = 0; m = 0;
	for (i = 5; i <= NF; i++) { k = ((i - 1) % 4) + 1; n++; d = ($i - $k) / $k; if (d < 0) d = -d; if (d > m) m = d } ok = (n == 8) && (m <= 1e-6);
	printf "%-24s n=%d max rel err=%.1e -> %s (<= 1e-6)\n", "brick er -> 1 = none", n, m, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' || status=1
# 接地するのは面に載った導体だけ : 浮いた板は nodetol を高さより大きくしても変わらない。給電点 (ポートで地板と結ばれた節点) は、
# ブリックや面内の板の格子点と重なっても短絡しない (リード 0 H の給電 = 直結、板あり = 板なし)
gpx() {
	printf 'OpenPEEC 1 0\ncapacitance = 1\ngroundplane = 0\nfrequency = 1e8 1e8 0\n%b\nend\n' "$1" > "$WORK/gpx.peec"
	run gpx.peec 2> /dev/null
	awk -F, 'NR == 2 { printf "%s", $4 }' "$csv"
}
v1='plate = 0 0 5e-4 .02 0 0 0 .02 0 1e-5 5.8e7 2 2\nnode = 1 0 0 5e-4\nport = 1 0 50'
v2='plate = .004 .004 .002 .004 0 0 0 .004 0 1e-5 5.8e7 2 2\nnode = 1 .004 .004 .002\ndielectric = 0 0 0 .012 0 0 0 .012 0 .002 4 3 3 2'
v3='wire = .004 .004 0 .004 .004 .02 1e-4 0 6\nnode = 1 .004 .004 0\nport = 1 0 50'
set -- "$(gpx "$v1")" "$(gpx "$v1\nnodetol = 1e-3")" "$(gpx "$v2\nport = 1 0 50")" "$(gpx "$v2\nnode = 5 .004 .004 0\ninductor = L1 5 1 1e-15\nport = 5 0 50")" \
	"$(gpx "$v3")" "$(gpx "$v3\nplate = 0 0 0 .012 0 0 0 .012 0 1e-5 5.8e7 3 3")"
echo "$*" | awk '{ n = 0; m = 0; for (i = 1; i < NF; i += 2) { n++; d = ($(i + 1) - $i) / $i; if (d < 0) d = -d; if (d > m) m = d } ok = (NF == 6) && (m <= 1e-5);
	printf "%-24s %d pairs max rel err=%.1e -> %s (<= 1e-5)\n", "gp plane tolerance", n, m, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' || status=1
# ブリックを貫く線とブリックの枝の M = 平行なフィラメントの相互インダクタンスを断面 4 x 4 mm で平均した値。
# 厚みを無視すると 1.9 倍になり、結合の行列が正定値でなくなる (過渡解析が発散する。そのときは警告を出す)
printf 'OpenPEEC 1 0\nspice = 1\ncapacitance = 1\nwire = 5e-4 0 0 5e-4 0 1e-3 1e-4 5.8e7 1\nnode = 1 5e-4 0 0\nresistor = 1 0 1\nport = 1 0 50\ndielectric = -.004 -.004 0 .008 0 0 0 .008 0 1e-3 4 2 2 1\nfrequency = 1e8 1e8 0\nend\n' > "$WORK/kvia.peec"
run kvia.peec
kvbad=0; grep -q 'not positive definite' "$log" && kvbad=1
awk -v bad="$kvbad" 'function asinh(x) { return log(x + sqrt((x * x) + 1)) }
	/^LS/ { split($1, a, "S"); l[a[2] + 0] = $4 }
	/^KS1_/ { split($1, a, "_"); k[a[2] + 0] = $4 }
	END { for (i in k) { m = k[i] * sqrt(l[1] * l[i]); if (m > mx) mx = m } n = 200; h = 4e-3 / n; z = 1e-3;
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) { x = ((i + 0.5) * h) - 2.5e-3; y = ((j + 0.5) * h) - 2e-3; d = sqrt((x * x) + (y * y));
			s += 2e-7 * ((z * asinh(z / d)) - sqrt((z * z) + (d * d)) + d) }
		s /= n * n; e = (mx - s) / s; if (e < 0) e = -e; ok = (bad == 0) && (e <= 3e-3);
		printf "%-24s M=%.4e expected=%.4e H, K positive definite -> %s (<= 0.3%%)\n", "spice wire in brick M", mx, s, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' "$WORK/peec.cir" || status=1
# 面内を走る線は断る (自分の鏡像と打ち消し合う)
printf 'OpenPEEC 1 0\ncapacitance = 1\ngroundplane = 0\nwire = 0 0 0 0.1 0 0 1e-3 0 2\nnode = 1 0 0 0\nport = 1 0 50\nfrequency = 1e6 1e6 0\nend\n' > "$WORK/gpw.peec"
if (cd "$WORK" && "$PEEC" -n 1 gpw.peec) > "$WORK/gpw.out" 2>&1 || ! grep -q 'runs in the ground plane' "$WORK/gpw.out"; then
	printf "%-24s -> NG\n" "wire in the gp plane" >&2
	status=1
else
	printf "%-24s -> OK (rejected with a message)\n" "wire in the gp plane"
fi

echo "--- plane wave incidence (external field excitation)"
# pw.csv の 1 行目 (port#1、単一周波数) から |Voc| と実効長を取り出す
getVoc() { awk -F, 'NR==2{print $5}' "$WORK/pw.csv"; }
getLeff() { awk -F, 'NR==2{print $6}' "$WORK/pw.csv"; }

# (ah) 半波長ダイポール : |l_eff| = lambda/pi = 0.663793 m (正弦電流分布の教科書値)
cp "$SRC/dipole_pw.peec" "$WORK/"
run dipole_pw.peec
chk "dipole pw leff" "$(getLeff)" 0.66379304 0.01

# (ai) 微小ループ : |Voc| = k E0 A = 8.383380e-3 V (ファラデーの法則 = 磁界結合。
#      ダイポールの電界結合とは別経路の判定)
cp "$SRC/loop_pw.peec" "$WORK/"
run loop_pw.peec
chk "loop pw |Voc| (kE0A)" "$(getVoc)" 8.383380e-3 0.005
# 磁界結合は E と 90 deg ずれるので Voc はほぼ純虚数 (残差は O((ks)^2))
awk -F, 'NR==2 {
	ar = ($3 < 0) ? -$3 : $3; rel = ar / $5;
	printf "%-24s |Re Voc|/|Voc|=%.4f -> %s (<= 0.05)\n", "loop pw quadrature", rel, (rel <= 0.05) ? "OK" : "NG";
	exit (rel <= 0.05) ? 0 : 1
}' "$WORK/pw.csv" || status=1

# 誘起電流 : ループを 50 ohm で閉じると |I| = |Voc| / |R + R_wire + j wL|。
# 期待値はファラデーの法則と検証済みの L (loop_square) の組合せで、
# 誘起電流の実装とは独立。直列ループなので 4 区間の電流は等しい。
sed 's/^planewave = .*/planewave = 90 0 2 1.0\ndistribution = 1\nresistor = 1 5 50/' \
	"$SRC/loop_pw.peec" > "$WORK/loop_pw_load.peec"
run loop_pw_load.peec
awk -F, '$1 == "Ipw" {
	n++; if ($10 > mx) mx = $10; if ((mn == 0) || ($10 < mn)) mn = $10;
} END {
	spread = (mx > 0) ? ((mx - mn) / mx) : 1;
	ok = (n == 4) && (spread <= 1e-9);
	printf "%-24s segments=%d spread=%.3e -> %s\n", "loop pw I continuity", n, spread, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/dist.csv" || status=1
chk "loop pw induced |I|" "$(awk -F, '$1 == "Ipw" {print $10; exit}' "$WORK/dist.csv")" 1.239605e-4 0.005

# (aj) 相反定理 : 送信パス (farfield の放射ベクトル) と受信パス (planewave の
#      起電力) は独立な実装だが、離散化した系でも次の恒等式が厳密に成り立つ :
#        l_eff = rE * 2 lambda / (-j eta0),   Voc = -E0 (e^・l_eff)
#      (符号は mna_rhs_port の +1A 注入と Voc = v(n1)-v(n2) の向きの差)
#      到来方向・偏波を変えて突き合わせることで、位相規約・sinc 積分・
#      偏波ベクトル・角度依存が同時に検証される。
# recip <入力.peec のパス> <far.csv> <f[Hz]> <theta> <phi> <pol>
recip() {
	sed "s/^planewave = .*/planewave = $4 $5 $6 1.0/" "$1" > "$WORK/recip_t.peec"
	run recip_t.peec
	awk -F, -v th="$4" -v ph="$5" -v pol="$6" -v fr="$3" -v lb="$1" '
	BEGIN {c = 2.99792458e8; lam = c / fr; eta = 4 * atan2(0, -1) * 1e-7 * c; fac = 2 * lam / eta}
	NR == FNR && FNR > 1 && (($2 + 0) == th) && (($3 + 0) == ph) {
		if (pol == 1) {a = $4; b = $5} else {a = $6; b = $7}
		got = 1; next
	}
	FNR == 2 && got {
		# E0 = 1 : Re = fac*Im(rE)、Im = -fac*Re(rE)
		er = fac * b; ei = -fac * a;
		dr = $3 - er; di = $4 - ei;
		d = sqrt((dr * dr) + (di * di)) / (sqrt((er * er) + (ei * ei)) + 1e-12);
		ok = (d <= 1e-6);
		printf "%-24s rel.diff=%.3e -> %s\n", sprintf("recip %d/%d/p%d", th, ph, pol), d, ok ? "OK" : "NG";
		exit ok ? 0 : 1
	}
	END {if (!got) {printf "*** far.csv row (%d, %d) not found for %s\n", th, ph, lb; exit 1}}
	' "$2" "$WORK/pw.csv" || status=1
}

# 非対称な折れ曲がりダイポール : パターンが theta / phi 両成分を持つ
cp "$SRC/bent_pw.peec" "$WORK/"
run bent_pw.peec
cp "$WORK/far.csv" "$WORK/far_bent.csv"
for spec in "30 45 1" "60 120 1" "90 30 2" "120 255 2" "45 90 2"; do
	# shellcheck disable=SC2086
	recip "$SRC/bent_pw.peec" "$WORK/far_bent.csv" 1.5e8 $spec
done

# (ak) 地板ありの相反 : 送信側の鏡像 (farfield) と受信側の PEC 反射波
#      (planewave) が整合していることの判定。上半球のみ (theta <= 90)
sed -e 's/^frequency = .*/frequency = 1.4376e8 1.4376e8 0/' \
    -e 's/^title = .*/title = monopole receiving\nfarfield = 18 24\nplanewave = 60 0 1 1.0/' \
    "$SRC/monopole_gp.peec" > "$WORK/mono_pw.peec"
run mono_pw.peec
cp "$WORK/far.csv" "$WORK/far_mono.csv"
recip "$WORK/mono_pw.peec" "$WORK/far_mono.csv" 1.4376e8 60 0 1

# (bj) コーナーの相反 : 送信の鏡像 7 個 (farfield) と受信の反射波 7 個 (planewave、
#      面ごとの位相 2 k r^_a c_a の和) が整合すること。面は原点から外した位置。
#      面の裏・z 面の下は除き、各面の手前 (cos phi > 0、sin phi > 0) の方向で判定
awk '{print} /^title = /{print "groundplane = -0.3"; print "groundplane = x -0.25"; print "groundplane = y -0.2"}' \
	"$SRC/bent_pw.peec" > "$WORK/bent_corner3.peec"
run bent_corner3.peec
cp "$WORK/far.csv" "$WORK/far_corner3.csv"
chk "corner3 ff efficiency" "$(getEff)" 1.0 0.005
for spec in "60 30 1" "30 45 2" "75 60 2" "45 15 1" "85 75 1"; do
	# shellcheck disable=SC2086
	recip "$WORK/bent_corner3.peec" "$WORK/far_corner3.csv" 1.5e8 $spec
done
# 2 面 (x, z) : y < 0 の方向も使える
sed '/^groundplane = y/d' "$WORK/bent_corner3.peec" > "$WORK/bent_corner2.peec"
run bent_corner2.peec
cp "$WORK/far.csv" "$WORK/far_corner2.csv"
chk "corner2 ff efficiency" "$(getEff)" 1.0 0.005
for spec in "60 330 2" "80 300 1" "40 0 1"; do
	# shellcheck disable=SC2086
	recip "$WORK/bent_corner2.peec" "$WORK/far_corner2.csv" 1.5e8 $spec
done

echo "--- higher-order current basis (basis = 1)"
# (bm) 区分線形の電流基底 (basis.c) : 独立実装 (tools/basis_study.py) との一致、
#      粗い格子での精度、放射効率、鏡像、対称性、送受の相反、低周波の極限
addbasis() { awk '{print} /^title = /{print "basis = 1"}' "$1"; }
zrel() { awk -F, -v r="$1" -v x="$2" 'NR == 2 {printf "%.9e", sqrt((($3 - r) ^ 2) + (($4 - x) ^ 2)) / sqrt((r * r) + (x * x))}' "$csv"; }
cp "$SRC/basis_dipole.peec" "$WORK/"
run basis_dipole.peec
r1n4=$(getR)
chk "basis1 ff efficiency" "$(getEff)" 1.0 0.005
awk -v e="$(zrel 70.05859 -4.727462)" 'BEGIN {ok = (e <= 2e-4);
	printf "%-24s |dZ|/|Z|=%.3e -> %s (<= 2e-4)\n", "basis1 = study (4/arm)", e, ok ? "OK" : "NG"; exit ok ? 0 : 1}' || status=1
sed 's/ 5.8e7 4$/ 5.8e7 8/' "$SRC/basis_dipole.peec" > "$WORK/basis_dipole8.peec"
run basis_dipole8.peec
r1n8=$(getR)
awk -v e="$(zrel 71.43439 -1.758106)" 'BEGIN {ok = (e <= 2e-4);
	printf "%-24s |dZ|/|Z|=%.3e -> %s (<= 2e-4)\n", "basis1 = study (8/arm)", e, ok ? "OK" : "NG"; exit ok ? 0 : 1}' || status=1
# 粗い格子での精度 : 参照は従来の基底の片腕 32 分割
for nd in 4 8 32; do
	sed -e '/^basis/d' -e "s/ 5.8e7 4\$/ 5.8e7 $nd/" "$SRC/basis_dipole.peec" > "$WORK/basis0_dipole$nd.peec"
	run "basis0_dipole$nd.peec"
	eval "r0n$nd=\$(getR)"
done
awk -v a="$r1n4" -v b="$r0n4" -v c="$r1n8" -v d="$r0n8" -v r="$r0n32" 'BEGIN {
	e14 = a - r; e04 = b - r; e18 = c - r; e08 = d - r;
	ok = ((e14 < 0 ? -e14 : e14) * 3 <= (e04 < 0 ? -e04 : e04)) && ((e18 < 0 ? -e18 : e18) < (e08 < 0 ? -e08 : e08));
	printf "%-24s Rin err 4/arm %+.3f vs %+.3f, 8/arm %+.3f vs %+.3f ohm -> %s (4/arm <= 1/3, 8/arm smaller)\n", "basis1 coarse accuracy", e14, e04, e18, e08, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# 鏡像 : モノポール = ダイポール/2 (全周波数)
addbasis "$SRC/dipole_halfwave.peec" > "$WORK/basis_dh.peec"
run basis_dh.peec
cp "$csv" "$WORK/zin_basis_dh.csv"
addbasis "$SRC/monopole_gp.peec" > "$WORK/basis_mono.peec"
run basis_mono.peec
paste -d, "$WORK/zin_basis_dh.csv" "$csv" | awk -F, 'NR > 1 {
	e = sqrt((($10 - ($3 / 2)) ^ 2) + (($11 - ($4 / 2)) ^ 2)) / sqrt((($3 / 2) ^ 2) + (($4 / 2) ^ 2)); if (!(e <= mx)) mx = e; n++
} END {
	ok = (n == 13) && (mx <= 1e-6);
	printf "%-24s rows=%d max rel=%.3e -> %s (<= 1e-6)\n", "basis1 monopole = dip/2", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# Galerkin の対称性 : 2 素子アレイの S21 = S12
sed '/^nearfield/d' "$SRC/array_dipoles.peec" > "$WORK/basis_arr0.peec"
addbasis "$WORK/basis_arr0.peec" > "$WORK/basis_arr.peec"
run basis_arr.peec
awk 'NF == 9 && $1 !~ /^[!#]/ {d = sqrt((($4 - $6) ^ 2) + (($5 - $7) ^ 2)) / sqrt(($4 ^ 2) + ($5 ^ 2)); n++}
END {ok = (n == 1) && (d <= 1e-9);
	printf "%-24s |S21-S12|/|S21|=%.3e -> %s (<= 1e-9)\n", "basis1 2-port symmetry", d, ok ? "OK" : "NG"; exit ok ? 0 : 1}' "$WORK/peec.s2p" || status=1
# 送受の相反 (遠方界の傾斜関数の項と平面波の右辺の電荷行)
addbasis "$SRC/bent_pw.peec" > "$WORK/basis_bent.peec"
run basis_bent.peec
cp "$WORK/far.csv" "$WORK/far_basis_bent.csv"
for spec in "30 45 1" "90 30 2" "120 255 2"; do
	# shellcheck disable=SC2086
	recip "$WORK/basis_bent.peec" "$WORK/far_basis_bent.csv" 1.5e8 $spec
done
addbasis "$WORK/mono_pw.peec" > "$WORK/basis_mono_pw.peec"
run basis_mono_pw.peec
cp "$WORK/far.csv" "$WORK/far_basis_mono.csv"
recip "$WORK/basis_mono_pw.peec" "$WORK/far_basis_mono.csv" 1.4376e8 30 90 1
# 低周波 (1 kHz) では basis = 0 と一致 (K, X の結合は omega^2 で消える)
awk '{sub(/^frequency = .*/, "frequency = 1e3 1e3 0"); print} /^title = /{print "capacitance = 1"}' \
	"$SRC/wire_gp.peec" > "$WORK/basis_lf0.peec"
run basis_lf0.peec
cp "$csv" "$WORK/zin_basis_lf0.csv"
addbasis "$WORK/basis_lf0.peec" > "$WORK/basis_lf1.peec"
run basis_lf1.peec
paste -d, "$WORK/zin_basis_lf0.csv" "$csv" | awk -F, 'NR == 2 {
	e = sqrt((($10 - $3) ^ 2) + (($11 - $4) ^ 2)) / sqrt(($3 ^ 2) + ($4 ^ 2));
	ok = (e <= 1e-9);
	printf "%-24s rel=%.3e -> %s (<= 1e-9)\n", "basis1 low-f = basis0", e, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# 近傍界 (傾斜関数の電流を電荷サブセルの求積点で積分) : r = 2000 m (kr = 6000) の
# |E| r が遠方界 (傾斜関数の項は閉形式) の |rE| に一致 (2 方向、1e-4)。
# 傾斜関数を落とすと 6% ずれる (basis = 0 の 62.52 vs 58.65 V)
awk '{print} /^title = /{print "nearfield = 2000 0 0  2000 0 0  0 0 0"; print "nearfield = 1500 866.0254037844386 1000  1500 866.0254037844386 1000  0 0 0"}' \
	"$SRC/basis_dipole.peec" > "$WORK/basis_nf.peec"
run basis_nf.peec
awk -F, 'FILENAME == ARGV[1] {if ((FNR > 1) && ((($2 + 0 == 90) && ($3 + 0 == 0)) || (($2 + 0 == 60) && ($3 + 0 == 30)))) ff[$2 + 0] = sqrt(($4 ^ 2) + ($5 ^ 2) + ($6 ^ 2) + ($7 ^ 2)); next}
FNR > 1 {
	r = sqrt(($2 ^ 2) + ($3 ^ 2) + ($4 ^ 2)); th = int(atan2(sqrt(($2 ^ 2) + ($3 ^ 2)), $4) * 180 / atan2(0, -1) + 0.5);
	e = sqrt(($5 ^ 2) + ($6 ^ 2) + ($7 ^ 2) + ($8 ^ 2) + ($9 ^ 2) + ($10 ^ 2)) * r;
	d = (e / ff[th]) - 1; if (d < 0) d = -d; if (!(d <= mx)) mx = d; n++
} END {
	ok = (n == 2) && (mx <= 1e-4);
	printf "%-24s points=%d max||E|r/|rE|-1|=%.3e -> %s (<= 1e-4)\n", "basis1 near = far", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/far.csv" "$WORK/near.csv" || status=1
# 地板上の境界条件 (接線 E と法線 H が 0) : ポート励振と平面波 (入射 + 反射 + 散乱)
addbasis "$SRC/gp_near.peec" > "$WORK/basis_gpn.peec"
awk '{print} /^title = /{print "planewave = 60 30 1 1.0"}' "$WORK/basis_gpn.peec" > "$WORK/basis_gpn_pw.peec"
run basis_gpn_pw.peec
cp "$WORK/near.csv" "$WORK/near_basis_gpn.csv"
for nf in near_basis_gpn.csv nearpw.csv; do
	if [ "$nf" = nearpw.csv ]; then lbn="basis1 gp bc (planewave)"; else lbn="basis1 gp bc (port)"; fi
	awk -F, -v lb="$lbn" 'NR > 1 {
		n++; et = sqrt(($5 ^ 2) + ($6 ^ 2) + ($7 ^ 2) + ($8 ^ 2)); hz = sqrt(($15 ^ 2) + ($16 ^ 2));
		re = ($17 > 0) ? (et / $17) : 1; if (!(re <= mre)) mre = re;
		rh = ($18 > 0) ? (hz / $18) : 1; if (!(rh <= mrh)) mrh = rh
	} END {
		ok = (n == 2) && (mre <= 1e-12) && (mrh <= 1e-12);
		printf "%-24s points=%d |Etan|/|E|=%.3e |Hz|/|H|=%.3e -> %s\n", lb, n, mre, mrh, ok ? "OK" : "NG";
		exit ok ? 0 : 1
	}' "$WORK/$nf" || status=1
done
# スレッド数不変性 (-n 1 / -n 4 の near.csv がビット一致)
(cd "$WORK" && "$PEEC" -n 1 basis_gpn_pw.peec > /dev/null && cp near.csv near_b1.csv && "$PEEC" -n 4 basis_gpn_pw.peec > /dev/null)
if cmp -s "$WORK/near_b1.csv" "$WORK/near.csv"; then
	printf "%-24s -> OK (near.csv identical for -n 1 / -n 4)\n" "basis1 near threads"
else
	printf "%-24s -> NG (near.csv differs between -n 1 and -n 4)\n" "basis1 near threads" >&2
	status=1
fi
# 書き間違い・未対応の組み合わせは拒否 : capacitance = 0、面導体、断面分割、basis = 2
nbad=0
awk '{print} /^title = /{print "basis = 1"}' "$SRC/wire_gp.peec" > "$WORK/basis_bad1.peec"
addbasis "$SRC/compress_cap.peec" | sed '/^compression/d' > "$WORK/basis_bad2.peec"
awk '{print} /^title = /{print "basis = 1"; print "capacitance = 1"}' "$SRC/wire_prox.peec" > "$WORK/basis_bad3.peec"
sed 's/^basis = 1$/basis = 2/' "$SRC/basis_dipole.peec" > "$WORK/basis_bad4.peec"
for k in 1 2 3 4; do
	if (cd "$WORK" && "$PEEC" -n 1 "basis_bad$k.peec" > basis_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
done
if [ "$nbad" -eq 4 ]; then
	printf "%-24s -> OK (4/4 unsupported inputs rejected)\n" "basis parser guard"
else
	printf "%-24s -> NG (%d/4 unsupported inputs rejected)\n" "basis parser guard" "$nbad" >&2
	status=1
fi

# (aq) 周波数分散 (単極 Debye) : 空気ケースとのアドミタンス差が
#      dY(f) = j w eps0 (epsr*(f) - 1) A/d に一致すること (等電位面間の
#      過剰ラダーは周波数ごとに厳密)。3 点 (f_relax/100, f_relax,
#      100 f_relax) x (G, B) の最大相対誤差で判定。期待値は Debye の
#      解析式そのもので、コードの出力を使わない。
cp "$SRC/diel_debye.peec" "$WORK/"
run diel_debye.peec
cp "$csv" "$WORK/zin_debye.csv"
sed '/^dielectric/d' "$SRC/diel_debye.peec" > "$WORK/diel_debye_air.peec"
run diel_debye_air.peec
paste -d, "$WORK/zin_debye.csv" "$csv" | awk -F, 'BEGIN {
	PI = atan2(0, -1); e0 = 8.854187817620389e-12;
	K = e0 * 0.0016 / 4e-4; es = 4; ei = 2; fr = 1e5
}
NR > 1 {
	f = $2; w = 2 * PI * f;
	d1 = ($3 * $3) + ($4 * $4);   g1 = $3 / d1;  b1 = -$4 / d1;
	d2 = ($10 * $10) + ($11 * $11); g2 = $10 / d2; b2 = -$11 / d2;
	q = f / fr; den = 1 + (q * q);
	a = ei + ((es - ei) / den); b = -(es - ei) * q / den;
	eG = w * K * (-b); eB = w * K * (a - 1);
	dg = ((g1 - g2) / eG) - 1; if (dg < 0) dg = -dg; if (dg > mx) mx = dg;
	db = ((b1 - b2) / eB) - 1; if (db < 0) db = -db; if (db > mx) mx = db;
	n++
} END {
	ok = (n == 3) && (mx <= 2e-3);
	printf "%-24s freqs=%d max rel err=%.3e -> %s (<= 2e-3)\n", "debye dY (3 freqs)", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

# (ar) 多極 Debye : 2 極 (eps_inf = 2, de = 1 @ 10 kHz, de = 3 @ 1 MHz) で
#      dY(f) = j w eps0 (epsr*(f) - 1) A/d、epsr* = eps_inf + sum_k de_k/(1 + j f/f_k)
#      に一致すること。5 点 x (G, B) の最大相対誤差で判定。単極では作れない
#      「2 段の緩和」を通る経路で、期待値は解析式そのもの (コード非依存)。
cp "$SRC/diel_debye2.peec" "$WORK/"
run diel_debye2.peec
cp "$csv" "$WORK/zin_debye2.csv"
sed '/^dielectric/d' "$SRC/diel_debye2.peec" > "$WORK/diel_debye2_air.peec"
run diel_debye2_air.peec
paste -d, "$WORK/zin_debye2.csv" "$csv" | awk -F, 'BEGIN {
	PI = atan2(0, -1); e0 = 8.854187817620389e-12;
	K = e0 * 0.0016 / 4e-4; ei = 2;
	f1 = 1e4; d1e = 1; f2 = 1e6; d2e = 3
}
NR > 1 {
	f = $2; w = 2 * PI * f;
	da = ($3 * $3) + ($4 * $4);   g1 = $3 / da;  b1 = -$4 / da;
	db = ($10 * $10) + ($11 * $11); g2 = $10 / db; b2 = -$11 / db;
	q1 = f / f1; n1 = 1 + (q1 * q1);
	q2 = f / f2; n2 = 1 + (q2 * q2);
	a = ei + (d1e / n1) + (d2e / n2);
	b = -((d1e * q1 / n1) + (d2e * q2 / n2));
	eG = w * K * (-b); eB = w * K * (a - 1);
	dg = ((g1 - g2) / eG) - 1; if (dg < 0) dg = -dg; if (dg > mx) mx = dg;
	dbv = ((b1 - b2) / eB) - 1; if (dbv < 0) dbv = -dbv; if (dbv > mx) mx = dbv;
	n++
}
END {
	ok = (n == 5) && (mx <= 2e-3);
	printf "%-24s freqs=%d max rel err=%.3e -> %s (<= 2e-3)\n", "debye2 dY (5 freqs)", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

# 同じ周波数の極への分割は恒等式 :
#   de/(1 + jf/f0) = de_a/(1 + jf/f0) + de_b/(1 + jf/f0)   (de = de_a + de_b)
# なので、単極 (de = 2 @ 100 kHz) を 2 極 (0.5 と 1.5、どちらも 100 kHz) に
# 割った入力は bit 単位で同じ結果になるはず。多極の和の経路そのものの番人。
sed 's/ 2 0 2 1e5$/ 2 0 2 1e5 0.5 1e5 1.5/' "$SRC/diel_debye.peec" > "$WORK/diel_debye_split.peec"
run diel_debye_split.peec
if cmp -s "$WORK/zin_debye.csv" "$csv"; then
	printf "%-24s -> OK (同一周波数の極への分割が完全一致)\n" "debye pole split"
else
	printf "%-24s -> NG (分割で結果が変わった)\n" "debye pole split" >&2
	status=1
fi

# (as) Lorentz (共振型) 分散 : 1 極 (eps_inf = 2, de = 2 @ f0 = 1 MHz,
#      g = 200 kHz) で共振をまたぐ 5 点 x (G, B) が
#      dY(f) = j w eps0 (epsr*(f) - 1) A/d、
#      epsr* = eps_inf + de/(1 - q^2 + j q r) (q = f/f0, r = g/f0)
#      に一致すること。共振の上で epsr' < 0 (枝が誘導性) になる Debye では
#      通らない経路を含む。期待値は Lorentz の解析式そのもの (コード非依存)。
cp "$SRC/diel_lorentz.peec" "$WORK/"
run diel_lorentz.peec
cp "$csv" "$WORK/zin_lorentz.csv"
sed '/^dielectric/d' "$SRC/diel_lorentz.peec" > "$WORK/diel_lorentz_air.peec"
run diel_lorentz_air.peec
paste -d, "$WORK/zin_lorentz.csv" "$csv" | awk -F, 'BEGIN {
	PI = atan2(0, -1); e0 = 8.854187817620389e-12;
	K = e0 * 0.0016 / 4e-4; ei = 2; f0 = 1e6; de = 2; g = 2e5
}
NR > 1 {
	f = $2; w = 2 * PI * f;
	da = ($3 * $3) + ($4 * $4);   g1 = $3 / da;  b1 = -$4 / da;
	db = ($10 * $10) + ($11 * $11); g2 = $10 / db; b2 = -$11 / db;
	q = f / f0; r = g / f0; x = 1 - (q * q); y = q * r; dn = (x * x) + (y * y);
	a = ei + (de * x / dn); b = -de * y / dn;
	if (a < 0) nneg++;
	eG = w * K * (-b); eB = w * K * (a - 1);
	dg = ((g1 - g2) / eG) - 1; if (dg < 0) dg = -dg; if (dg > mx) mx = dg;
	dbv = ((b1 - b2) / eB) - 1; if (dbv < 0) dbv = -dbv; if (dbv > mx) mx = dbv;
	n++
}
END {
	ok = (n == 5) && (nneg == 2) && (mx <= 2e-3);
	printf "%-24s freqs=%d (eps'"'"'<0: %d) max rel err=%.3e -> %s (<= 2e-3)\n", "lorentz dY (5 freqs)", n, nneg, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

# (at) Debye 極と Lorentz 極の混在 (Lorentz 2 @ 100 kHz g = 50 kHz を先、
#      Debye 1 @ 1 kHz を後に書く) : 5 点 x (G, B) が極の解析式の和に
#      一致すること。種類の違う極を任意の順で並べるパーサの逐次読みと、
#      mna.c の極ごとの分岐の番人。
cp "$SRC/diel_lorentz2.peec" "$WORK/"
run diel_lorentz2.peec
cp "$csv" "$WORK/zin_lorentz2.csv"
sed '/^dielectric/d' "$SRC/diel_lorentz2.peec" > "$WORK/diel_lorentz2_air.peec"
run diel_lorentz2_air.peec
paste -d, "$WORK/zin_lorentz2.csv" "$csv" | awk -F, 'BEGIN {
	PI = atan2(0, -1); e0 = 8.854187817620389e-12;
	K = e0 * 0.0016 / 4e-4; ei = 2;
	f0 = 1e5; dl = 2; g = 5e4; fd = 1e3; dd = 1
}
NR > 1 {
	f = $2; w = 2 * PI * f;
	da = ($3 * $3) + ($4 * $4);   g1 = $3 / da;  b1 = -$4 / da;
	db = ($10 * $10) + ($11 * $11); g2 = $10 / db; b2 = -$11 / db;
	q = f / f0; r = g / f0; x = 1 - (q * q); y = q * r; dn = (x * x) + (y * y);
	qd = f / fd; nd = 1 + (qd * qd);
	a = ei + (dl * x / dn) + (dd / nd);
	b = -((dl * y / dn) + (dd * qd / nd));
	eG = w * K * (-b); eB = w * K * (a - 1);
	dg = ((g1 - g2) / eG) - 1; if (dg < 0) dg = -dg; if (dg > mx) mx = dg;
	dbv = ((b1 - b2) / eB) - 1; if (dbv < 0) dbv = -dbv; if (dbv > mx) mx = dbv;
	n++
}
END {
	ok = (n == 5) && (mx <= 2e-3);
	printf "%-24s freqs=%d max rel err=%.3e -> %s (<= 2e-3)\n", "lorentz+debye dY", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

# 書き間違いは静かに通さず拒否されること : 減衰幅 g <= 0、語の過不足
# (lorentz の後ろが 2 語)、強度の和が epsr - eps_inf と不一致
nbad=0
for dl in "4 8 8 2 0 2 lorentz 1e6 2 0" \
          "4 8 8 2 0 2 lorentz 1e6 2" \
          "4 8 8 2 0 2 lorentz 1e6 1.5 2e5"; do
	sed "s/^dielectric = \(.*0\.0004\) .*/dielectric = \1 $dl/" "$SRC/diel_lorentz.peec" > "$WORK/diel_lorentz_bad.peec"
	if (cd "$WORK" && "$PEEC" -n 1 diel_lorentz_bad.peec > diel_lorentz_bad.out 2>&1); then
		:
	else
		nbad=$((nbad + 1))
	fi
done
if [ "$nbad" -eq 3 ]; then
	printf "%-24s -> OK (3/3 malformed inputs rejected)\n" "lorentz parser guard"
else
	printf "%-24s -> NG (%d/3 malformed inputs rejected)\n" "lorentz parser guard" "$nbad" >&2
	status=1
fi

# (ba) 導電性の誘電体 : Drude 項 (eps_inf = 3、fp = 4 MHz、g = 1 MHz) と一定の
#      導電率 (epsr = 4、sigma = 1e-3 S/m)。空気ケースとの差
#      dY(f) = j w eps0 (epsr*(f) - 1) A/d を 5 点 x (G, B) で解析式と比べる。
#      ddy <ファイル> <a/b の式の種類> : 最大相対誤差と点数
ddy() {
	paste -d, "$1" "$csv" | awk -F, -v kind="$2" 'BEGIN {
		PI = atan2(0, -1); e0 = 8.854187817620389e-12; K = e0 * 0.0016 / 4e-4
	}
	NR > 1 {
		f = $2; w = 2 * PI * f;
		da = ($3 * $3) + ($4 * $4);     g1 = $3 / da;  b1 = -$4 / da;
		db = ($10 * $10) + ($11 * $11); g2 = $10 / db; b2 = -$11 / db;
		if (kind == "drude") {
			fp = 4e6; g = 1e6; den = (f ^ 4) + ((f * g) ^ 2);
			a = 3 - (fp * fp * f * f / den); b = -(fp * fp * f * g / den)
		} else {
			a = 4; b = -1e-3 / (w * e0)
		}
		eG = w * K * (-b); eB = w * K * (a - 1);
		dg = ((g1 - g2) / eG) - 1; if (dg < 0) dg = -dg; if (!(dg <= mx)) mx = dg;
		dbv = ((b1 - b2) / eB) - 1; if (dbv < 0) dbv = -dbv; if (!(dbv <= mx)) mx = dbv;
		n++
	} END {printf "%d %.3e\n", n, mx}'
}
for kind in drude sigma; do
	cp "$SRC/diel_$kind.peec" "$WORK/"
	run "diel_$kind.peec"
	cp "$csv" "$WORK/zin_$kind.csv"
	sed '/^dielectric/d' "$SRC/diel_$kind.peec" > "$WORK/diel_${kind}_air.peec"
	run "diel_${kind}_air.peec"
	cp "$csv" "$WORK/zin_${kind}_air.csv"
	set -- $(ddy "$WORK/zin_$kind.csv" "$kind")
	awk -v n="$1" -v e="$2" -v lb="$kind dY (5 freqs)" 'BEGIN {
		ok = (n == 5) && (e <= 2e-3);
		printf "%-24s freqs=%d max rel err=%.3e -> %s (<= 2e-3)\n", lb, n, e, ok ? "OK" : "NG";
		exit ok ? 0 : 1
	}' || status=1
done
# epsr = 1 でも導電性があればセルを作る (分極なし・伝導だけ) : G = sigma A/d = 4 mS
sed 's/ 0.0004 4 8 8 2 0 4 sigma 1e-3$/ 0.0004 1 8 8 2 0 1 sigma 1e-3/' "$SRC/diel_sigma.peec" > "$WORK/diel_sigma1.peec"
run diel_sigma1.peec
cp "$csv" "$WORK/zin_sigma1.csv"
chk "sigma brick (epsr=1) G" "$(paste -d, "$WORK/zin_sigma1.csv" "$WORK/zin_sigma_air.csv" | awk -F, 'NR == 2 {
	print ($3 / (($3 * $3) + ($4 * $4))) - ($10 / (($10 * $10) + ($11 * $11)))}')" 4e-3 1e-3

# 書き間違いは拒否されること : Drude の fp <= 0・g <= 0・語の不足、
# 導電率 <= 0 (2 通り)、tand と導電率の併用
nbad=0
for dl in "0.0004 3 8 8 2 0 3 drude 0 1e6" "0.0004 3 8 8 2 0 3 drude 4e6 0" "0.0004 3 8 8 2 0 3 drude 4e6" \
          "0.0004 4 8 8 2 0 4 sigma 0" "0.0004 4 8 8 2 0 4 sigma -1e-3" "0.0004 4 8 8 2 0.01 4 sigma 1e-3"; do
	sed "s/ 0.0004 4 8 8 2 0 4 sigma 1e-3\$/ $dl/" "$SRC/diel_sigma.peec" > "$WORK/diel_bad.peec"
	if (cd "$WORK" && "$PEEC" -n 1 diel_bad.peec > diel_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
done
if [ "$nbad" -eq 6 ]; then
	printf "%-24s -> OK (6/6 malformed inputs rejected)\n" "drude/sigma parser guard"
else
	printf "%-24s -> NG (%d/6 malformed inputs rejected)\n" "drude/sigma parser guard" "$nbad" >&2
	status=1
fi

# --- 平面波の散乱遠方界とレーダー断面積 (planewave + farfield -> farpw.csv)
# getsig <key> [n] : peec.log の "farfield (planewave)" 行の n 番目 (既定 1) から
# sigma_scat / sigma_ext / sigma_abs を取り出す
getsig() {
	awk -v key="$1" -v nn="${2:-1}" 'index($0, "farfield (planewave)") {
		if (++n != nn) next;
		i = index($0, key " = "); s = substr($0, i + length(key) + 3);
		split(s, a, " "); print a[1]; exit
	}' "$log"
}

# (ax) 短絡した微小ループ (磁気双極子) : y^ 方向の双方向 RCS、全散乱断面積、
#      光学定理の消光断面積を、ファラデー + オーム + 磁気双極子の放射から
#      作った解析値と比べる (L は Grover 式、R は DC 抵抗 : コード非依存)。
cp "$SRC/pw_loop_rcs.peec" "$WORK/"
run pw_loop_rcs.peec
lrcs() {
	awk -v q="$1" 'BEGIN {
		PI = atan2(0, -1); c = 299792458; mu0 = 4 * PI * 1e-7; eta0 = mu0 * c;
		w = 2 * PI * 1e7; k = w / c; A = 0.04; L = 7.24689e-7; R = 4.3906e-3 + 1e-6;
		z2 = (R * R) + (w * w * L * L);
		sy = (k ^ 4) * w * w * mu0 * mu0 * (A ^ 4) / (4 * PI * z2);
		sa = eta0 * R * k * k * A * A / z2;
		if (q == "y") printf "%.12e\n", sy;
		if (q == "s") printf "%.12e\n", 2 * sy / 3;
		if (q == "e") printf "%.12e\n", sa + (2 * sy / 3);
	}'
}
chk "loop RCS sigma(y^)" "$(awk -F, 'NR > 1 && ($2 + 0 == 90) && ($3 + 0 == 90) {print $8}' "$WORK/farpw.csv")" "$(lrcs y)" 0.01
chk "loop sigma_scat" "$(getsig sigma_scat)" "$(lrcs s)" 0.01
chk "loop sigma_ext (optical)" "$(getsig sigma_ext)" "$(lrcs e)" 0.01
# ループ軸方向 (theta = 0) : 閉じたループの放射ベクトルは 0 (残りは 1 um の
# ポートギャップ分だけ)
awk -F, 'NR > 1 {if ($2 + 0 == 0) {if ($8 > z) z = $8} if (($2 + 0 == 90) && ($3 + 0 == 90)) y = $8}
END {
	r = z / y; ok = (y > 0) && (r <= 1e-6);
	printf "%-24s sigma(axis)/sigma(y^)=%.3e -> %s (<= 1e-6)\n", "loop RCS axial null", r, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/farpw.csv" || status=1

# (ay) 負荷付き半波長ダイポール : エネルギー保存 sigma_e = sigma_s + sigma_L
#      (sigma_L = eta0 |V|^2 / (R_L E0^2)、V は pw.csv の端子電圧)。3 周波数。
cp "$SRC/pw_dipole_scat.peec" "$WORK/"
run pw_dipole_scat.peec
awk -F, -v RL=50 'FNR == NR {if (FNR > 1) v2[FNR - 1] = ($3 * $3) + ($4 * $4); next}
index($0, "farfield (planewave)") {
	n++;
	split($0, a, "sigma_scat = "); split(a[2], b, " "); ss = b[1];
	split($0, a, "sigma_ext = ");  split(a[2], b, " "); se = b[1];
	eta0 = 4 * atan2(0, -1) * 1e-7 * 299792458;
	d = (se - ss - (eta0 * v2[n] / RL)) / se; if (d < 0) d = -d; if (d > mx) mx = d
}
END {
	ok = (n == 3) && (mx <= 2e-3);
	printf "%-24s freqs=%d max|1-(s+L)/e|=%.3e -> %s (<= 2e-3)\n", "dipole scat energy", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/pw.csv" "$log" || status=1

# 補償定理 F_B = F_A,pw - I_L F_A,port (A = ポート開放、B = 負荷付き)。
# 平面波経路の誘起電流とポート経路の放射界の整合 (CSV の有効 10 桁で厳密)
cp "$WORK/farpw.csv" "$WORK/farpw_B.csv"
sed '/^resistor/d' "$SRC/pw_dipole_scat.peec" > "$WORK/pw_dipole_scat_open.peec"
run pw_dipole_scat_open.peec
awk -F, -v RL=50 '
FILENAME == ARGV[1] && FNR > 1 {vr[FNR - 1] = $3; vi[FNR - 1] = $4; next}
FILENAME == ARGV[2] && FNR > 1 {zr[FNR - 1] = $3; zi[FNR - 1] = $4; next}
FILENAME == ARGV[3] && FNR > 1 {k = $1 SUBSEP $2 SUBSEP $3; pt[k] = $4; pti[k] = $5; pp[k] = $6; ppi[k] = $7; next}
FILENAME == ARGV[4] && FNR > 1 {k = $1 SUBSEP $2 SUBSEP $3; at[k] = $4; ati[k] = $5; ap[k] = $6; api[k] = $7; if (!($1 in fi)) fi[$1] = ++nf; next}
FILENAME == ARGV[5] && FNR > 1 {
	k = $1 SUBSEP $2 SUBSEP $3; j = fi[$1];
	dr = zr[j] + RL; di = zi[j]; dd = (dr * dr) + (di * di);
	ir = ((vr[j] * dr) + (vi[j] * di)) / dd; ii = ((vi[j] * dr) - (vr[j] * di)) / dd;
	et = at[k] - ((ir * pt[k]) - (ii * pti[k])); eti = ati[k] - ((ir * pti[k]) + (ii * pt[k]));
	ep = ap[k] - ((ir * pp[k]) - (ii * ppi[k])); epi = api[k] - ((ir * ppi[k]) + (ii * pp[k]));
	d = sqrt((($4 - et) ^ 2) + (($5 - eti) ^ 2) + (($6 - ep) ^ 2) + (($7 - epi) ^ 2)); if (d > mx) mx = d;
	a = sqrt(($4 ^ 2) + ($5 ^ 2) + ($6 ^ 2) + ($7 ^ 2)); if (a > amax) amax = a; n++
}
END {
	r = (amax > 0) ? (mx / amax) : 1; ok = (n == 5328) && (r <= 1e-6);
	printf "%-24s dirs=%d max|F_B-(F_A-I_L F_port)|/max|F_B|=%.3e -> %s (<= 1e-6)\n", "farpw compensation", n, r, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/pw.csv" "$WORK/zin.csv" "$WORK/far.csv" "$WORK/farpw.csv" "$WORK/farpw_B.csv" || status=1

echo "--- transient (inverse FFT of the sweep)"
# (al) 周波数に依らない反射係数 : y(t) = S11 x(t) が全時刻で厳密に成り立つ。
#      励振と応答を同じ合成式で作るので帯域打ち切りも相殺する。
cp "$SRC/tdr_resistor.peec" "$WORK/"
for R in 50 150 1e-6 1e9; do
	sed "s/^resistor = .*/resistor = 1 0 $R/" "$SRC/tdr_resistor.peec" > "$WORK/tdr_r.peec"
	run tdr_r.peec
	awk -F, -v R="$R" 'NR > 1 && $1 == "X" {x[$4] = $5}
	NR > 1 && $1 == "S" {s[$4] = $5}
	END {
		s11 = (R - 50) / (R + 50);
		for (t in x) {d = s[t] - (s11 * x[t]); ad = (d < 0) ? -d : d; if (ad > mx) mx = ad}
		ok = (mx <= 1e-9);
		printf "%-24s max|y-S11*x|=%.3e -> %s\n", sprintf("tdr R=%s (S11=%+.1f)", R, s11), mx, ok ? "OK" : "NG";
		exit ok ? 0 : 1
	}' "$WORK/tran.csv" || status=1
done

# 励振パルスが解析的なガウス (ピーク 1、t0 = 4 sigma) になっていること
run tdr_resistor.peec
awk -F, 'BEGIN {sig = 0.483008 / 6.4e9; t0 = 4 * sig}
$1 == "X" {
	g = exp(-($4 - t0) * ($4 - t0) / (2 * sig * sig));
	d = $5 - g; ad = (d < 0) ? -d : d; if (ad > mx) mx = ad
} END {
	ok = (mx <= 5e-3);
	printf "%-24s max|x-gaussian|=%.3e -> %s (<= 5e-3)\n", "transient excitation", mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/tran.csv" || status=1

# 時間軸 : dt = 1/(2 fmax)、サンプル数 2N
awk -F, '$1 == "X" {n++; if (n == 2) dt = $4} END {
	ok = (n == 128) && ((dt - 7.8125e-11) < 1e-16) && ((7.8125e-11 - dt) < 1e-16);
	printf "%-24s samples=%d dt=%.6e -> %s\n", "transient time axis", n, dt, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/tran.csv" || status=1

# 対数掃引では時間軸が定義できないので拒否されること
sed 's/^frequency = .*/frequency = 1e8 6.4e9 63 log/' "$SRC/tdr_resistor.peec" > "$WORK/tdr_log.peec"
if (cd "$WORK" && "$PEEC" -n 1 tdr_log.peec > tdr_log.out 2>&1); then
	printf "%-24s -> NG (log sweep must be rejected)\n" "transient sweep guard" >&2
	status=1
else
	printf "%-24s -> OK (log sweep rejected)\n" "transient sweep guard"
fi

# (am) 微小ループ : v(t) = -(E0 A/c) dx/dt (Voc ∝ jω = 微分)。
#      合成が exp(+jwt) 規約で一貫していることの番人 (純抵抗の判定は
#      S11 が実数なので共役の取り違えを検出できない)
cp "$SRC/loop_tran.peec" "$WORK/"
run loop_tran.peec
awk -F, 'BEGIN {
	PI = atan2(0, -1); fmax = 1e7; att = 80;
	sig = sqrt(att * log(10) / (20 * 2 * PI * PI)) / fmax;   # transient.c と同じ式
	t0 = 4 * sig; K = 0.04 / 2.99792458e8                    # K = E0 A / c
}
$1 == "V" {
	# v(t) = -(E0 A/c) dx/dt,  dx/dt = -((t-t0)/sig^2) x(t)
	a = K * (($4 - t0) / (sig * sig)) * exp(-($4 - t0) * ($4 - t0) / (2 * sig * sig));
	d = $5 - a; ad = (d < 0) ? -d : d; if (ad > mx) mx = ad;
	aa = (a < 0) ? -a : a; if (aa > pk) pk = aa
} END {
	rel = mx / pk;
	ok = (rel <= 0.01);
	printf "%-24s max|v-(-(E0A/c)dx/dt)|/peak=%.4f -> %s (<= 0.01)\n", "loop transient (d/dt)", rel, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/tran.csv" || status=1

echo "--- dielectric (excess capacitance)"
# (ag) 平行平板 + εr = 4 ブリック : ΔC = (εr-1) eps0 A/d = 1.06250e-10 F。
#      平板は等電位面なので過剰容量ネットワークの合計は格子に依らず厳密
#      (縁効果は差で相殺、実測残差 ~1e-6)
getCzin() { awk -F, 'NR==2{printf "%.9e", -1/(6.283185307179586e6*$4)}' "$csv"; }
cp "$SRC/diel_pp.peec" "$WORK/"
run diel_pp.peec
cdiel=$(getCzin)
cp "$csv" "$WORK/zin_diel_lossless.csv"
sed '/^dielectric/d' "$SRC/diel_pp.peec" > "$WORK/diel_air.peec"
run diel_air.peec
cair=$(getCzin)
cp "$csv" "$WORK/zin_diel_air.csv"
chk "dielectric dC (pp)" "$(awk -v a="$cdiel" -v b="$cair" 'BEGIN{printf "%.9e", a-b}')" 1.0625025e-10 0.005
# 直方体以外 : 接する面の格子を揃えたブリックを並べて L 字形にする。節点は共有されて 1 つの誘電体になり、
# ΔC = (εr−1) ε0 (L 字の面積)/d = 上の 3/4
# (界面の節点の離散化誤差が格子幅に比例するので、4 分割と 8 分割から補外する)
for n in 4 8; do
	h=$((n / 2))
	sed -e "s/ 5.8e7 8 8\$/ 5.8e7 $n $n/" -e "s/^dielectric .*/dielectric = 0 0 0  0.04 0 0  0 0.02 0  0.0004 4 $n $h 2\\ndielectric = 0 0.02 0  0.02 0 0  0 0.02 0  0.0004 4 $h $h 2/" "$SRC/diel_pp.peec" > "$WORK/diel_ell.peec"
	run diel_ell.peec
	cell=$(getCzin)
	sed '/^dielectric/d' "$WORK/diel_ell.peec" > "$WORK/diel_ell0.peec"
	run diel_ell0.peec
	dell=$(awk -v a="$cell" -v b="$(getCzin)" 'BEGIN{printf "%.9e", a-b}')
	[ $n = 4 ] && dell4=$dell
done
chk "dielectric dC (L shape)" "$(awk -v a="$dell4" -v b="$dell" 'BEGIN{printf "%.9e", (2*b)-a}')" 7.96876875e-11 0.005
# 2 個に分けたブリック = 1 個のブリック
sed 's/^dielectric .*/dielectric = 0 0 0  0.04 0 0  0 0.04 0  0.0002 4 8 8 1\ndielectric = 0 0 0.0002  0.04 0 0  0 0.04 0  0.0002 4 8 8 1/' "$SRC/diel_pp.peec" > "$WORK/diel_two.peec"
run diel_two.peec
chk "dielectric split = one" "$(getCzin)" "$cdiel" 1e-6
# εr = 1 のブリックはセルを作らない = ブリック無しと bit 単位で一致
sed 's/ 4 8 8 2$/ 1 8 8 2/' "$SRC/diel_pp.peec" > "$WORK/diel_eps1.peec"
run diel_eps1.peec
if cmp -s "$WORK/zin_diel_air.csv" "$csv"; then
	printf "%-24s -> OK (epsr = 1 はブリック無しと完全一致)\n" "dielectric epsr=1 noop"
else
	printf "%-24s -> NG (epsr = 1 がブリック無しと不一致)\n" "dielectric epsr=1 noop" >&2
	status=1
fi

# 誘電正接 : epsr* = epsr (1 - j tand) の損失分は枝のコンダクタンスになる。
# 損失性平行平板の解析値 G = w eps0 epsr tand A/d
#   = 2pi*1e6 * 8.8541878e-12 * 4 * 0.02 * 0.0016/4e-4 = 1.780240e-5 S
# 真空部もフリンジも無損失なので Re(Yin) はこの値そのものになる
# (導体損の寄与は Re(Y) 換算 9e-10 S で 4 桁下)。コードとは独立な期待値。
sed 's/ 4 8 8 2$/ 4 8 8 2 0.02/' "$SRC/diel_pp.peec" > "$WORK/diel_tand.peec"
run diel_tand.peec
chk "dielectric G (tand)" \
	"$(awk -F, 'NR==2{d=($3*$3)+($4*$4); printf "%.9e", $3/d}' "$csv")" 1.780240e-5 0.005
# tand = 0 を明示しても従来 (省略時) と bit 単位で一致すること
sed 's/ 4 8 8 2$/ 4 8 8 2 0/' "$SRC/diel_pp.peec" > "$WORK/diel_tand0.peec"
run diel_tand0.peec
if cmp -s "$WORK/zin_diel_lossless.csv" "$csv"; then
	printf "%-24s -> OK (tand = 0 は省略時と完全一致)\n" "dielectric tand=0 noop"
else
	printf "%-24s -> NG (tand = 0 が省略時と不一致)\n" "dielectric tand=0 noop" >&2
	status=1
fi

echo "--- graded surface grids (grading = 1)"
# (ap) 縁寄せ格子。電荷密度の縁特異性 ~1/sqrt(d) に合わせ、plate/quad は
#      余弦分布、disk は正弦分布 (外周寄せ) で格子点を配置する。
# 容量の収束改善 : 同じ分割数で誤差が減り、8x8 の縁寄せが 16x16 の等間隔を
# 上回ること (未知数 1/4 で精度向上)。期待値は文献値 (plate_cap と同じ)。
awk '{print} /^title = /{print "grading = 1"}' "$SRC/plate_cap.peec" > "$WORK/plate_cap_g.peec"
run plate_cap_g.peec
cg=$(getC)
chk "graded plate C (8x8)" "$cg" 4.08100e-11 0.01
awk -v g="$cg" -v u16="$c16" 'BEGIN {
	eg = (g / 4.0810e-11) - 1; if (eg < 0) eg = -eg;
	eu = (u16 / 4.0810e-11) - 1; if (eu < 0) eu = -eu;
	ok = (eg < eu);
	printf "%-24s |err| graded8=%.4f%% uniform16=%.4f%% -> %s\n", "graded8 beats uniform16", eg * 100, eu * 100, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
awk '{print} /^title = /{print "grading = 1"}' "$SRC/disk_cap.peec" > "$WORK/disk_cap_g.peec"
run disk_cap_g.peec
chk "graded disk C (nring=4)" "$(getC)" 7.08335e-12 0.015

# 縁寄せ格子でも DC 抵抗の厳密性が保たれること (双対幅は格子座標の隣接
# 中点から導くので、非一様でも矩形格子なら厳密)。quad はバスのノード座標も
# 余弦位置に置いた専用サンプル (座標が食い違うと接続が外れて +46% ずれる)。
cp "$SRC/quad_square_graded.peec" "$WORK/"
run quad_square_graded.peec
chk "graded quad Rin (DC)" "$(getR)" 1.724138e-4 0.001
lgq=$(getL)
# 同一形状の plate 版 (矩形リボン閉形式 = 別経路) と L を比較 :
# グレーディングが多角形経路と矩形経路で同一の格子を作ることの番人
sed 's|^quad = .*|plate = 0 0 0  0.2 0 0  0 0.2 0  1e-4 5.8e7 8 8|' \
	"$SRC/quad_square_graded.peec" > "$WORK/plate_graded_ref.peec"
run plate_graded_ref.peec
chk "graded quad L vs plate" "$lgq" "$(getL)" 0.001
# 体積セル (ndivt) と長さ方向グレーディングの併用でも R_dc が保たれること
awk '{print} /^title = /{print "grading = 1"}' "$SRC/plate_thick.peec" > "$WORK/plate_thick_g.peec"
run plate_thick_g.peec
chk "graded thick plate R" "$(getR)" 8.6206897e-4 1e-4

echo "--- H-matrix compression (compression = 1)"
# (av) 単線ワイヤ (ndiv=200) : 解析解 (wire_single と同じ式) に一致すること。
#      細線カーネルの統一 (不変条件 1) により L は分割数に依存しないので、
#      期待値はコード非依存のまま。木が実際に分割され ACA + 前処理を通る。
cp "$SRC/compress_wire.peec" "$WORK/"
run compress_wire.peec
chk "compress wire L" "$(getL)" 1.320380e-6 0.001
chk "compress wire Rin (DC)" "$(getR)" 5.48810e-3 0.005

# (aw) 直交セル混在の面導体 : compression キーだけを外した密経路との相互検証。
#      格子状の面は Lp に厳密な 0 (直交セル) を大量に含み、素朴な部分ピボット
#      ACA が破綻する形 (ブロック誤差 0.76 がランクに依存しない) なので、
#      hmatrix.c の「未出現行からの再開」の番人になる。実測差 ~3e-7。
cp "$SRC/compress_plate.peec" "$WORK/"
run compress_plate.peec
cr=$(getR)
cx=$(getL)
sed '/^compression = /d' "$SRC/compress_plate.peec" > "$WORK/compress_plate_ref.peec"
run compress_plate_ref.peec
chk "compress plate Rin" "$cr" "$(getR)" 0.001
chk "compress plate L" "$cx" "$(getL)" 0.001

# 圧縮経路もスレッド数に依らずビット単位で一致すること (H 行列の matvec は
# 葉ごと、前処理は直列、GMRES の内積は直列)
(cd "$WORK" && "$PEEC" -n 1 compress_plate.peec > /dev/null)
cp "$csv" "$WORK/zin_comp_n1.csv"
(cd "$WORK" && "$PEEC" -n 4 compress_plate.peec > /dev/null)
if cmp -s "$WORK/zin_comp_n1.csv" "$csv"; then
	printf "%-24s -> OK (-n 1 と -n 4 が完全一致)\n" "compress thread invar."
else
	printf "%-24s -> NG (-n 1 と -n 4 が不一致)\n" "compress thread invar." >&2
	status=1
fi

# (ax) 容量性 PEEC の圧縮 : 電荷を陽な未知数にして C = P^-1 を作らない
#      定式化が密経路と同じ系であること。P 側の H 行列 (pot_entry) と、
#      前処理が 2 ブロック (Lp と P) を同時に消去できることの番人。
cp "$SRC/compress_cap.peec" "$WORK/"
run compress_cap.peec
kr=$(getR)
kx=$(getL)
sed '/^compression = /d' "$SRC/compress_cap.peec" > "$WORK/compress_cap_ref.peec"
run compress_cap_ref.peec
chk "compress cap Rin" "$kr" "$(getR)" 0.001
chk "compress cap L" "$kx" "$(getL)" 0.001

# 近似が入らない規模 (全ブロックが近傍) では電荷定式化は密経路と厳密に
# 一致するはず : 定式化そのもの (jw q と P q - v = 0) の番人
awk '{print} /^title = /{print "compression = 1"}' "$SRC/dipole_full.peec" > "$WORK/dipole_full_c.peec"
sed '/^acceleration/d' "$WORK/dipole_full_c.peec" > "$WORK/dipole_full_ct.peec"
run dipole_full_ct.peec
cp "$csv" "$WORK/zin_capc.csv"
sed '/^acceleration/d' "$SRC/dipole_full.peec" > "$WORK/dipole_full_dt.peec"
run dipole_full_dt.peec
paste -d, "$csv" "$WORK/zin_capc.csv" | awk -F, '
NR > 1 {
	dr = $3 - $10; di = $4 - $11; m = sqrt(($3 * $3) + ($4 * $4));
	e = sqrt((dr * dr) + (di * di)) / m; if (e > mx) mx = e
}
END {
	ok = (mx <= 1e-12);
	printf "%-24s max rel diff=%.3e -> %s\n", "compress cap exact", mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

# (ay) 疎な Schur 補元 (sparse.c) : 集中定数の枝を渡して、節点電位以外の
#      回路未知数 (i_L と、対角が構造的にゼロの i_V) を Schur に入れる。
#      閾値ピボットが対角を採れずに非対角へ落ちる経路と、最小次数の
#      消去グラフ (重複辺を潰さないと次数バケットを突き抜ける) の番人。
cp "$SRC/compress_schur.peec" "$WORK/"
run compress_schur.peec
kr=$(getR)
kx=$(getL)
sed '/^compression = /d' "$SRC/compress_schur.peec" > "$WORK/compress_schur_ref.peec"
run compress_schur_ref.peec
chk "compress schur Rin" "$kr" "$(getR)" 0.001
chk "compress schur L" "$kx" "$(getL)" 0.001

echo "--- multi-port S parameters"
# (q) 抵抗性 T 型 2 ポート : Z=[[75,50],[50,75]], Z0=50 -> S11=1/21, S21=8/21 (実数)
cp "$SRC/tnetwork_spara.peec" "$WORK/"
run tnetwork_spara.peec
chk "T-net S11 (real)" "$(getS S11 1)" 0.047619048 0.001
chk "T-net S21 (real)" "$(getS S21 1)" 0.380952381 0.001
# 相反性 S12 = S21 と対称性 S11 = S22 (この回路では厳密に成り立つ)
chk "T-net S12 = S21"  "$(getS S12 1)" "$(getS S21 1)" 0.001
chk "T-net S22 = S11"  "$(getS S22 1)" "$(getS S11 1)" 0.001

# (r) 直列 L 入り T 型 2 ポート (wL = 50 ohm) : S が複素数になる非対称・相反回路
cp "$SRC/tnetwork_l_spara.peec" "$WORK/"
run tnetwork_l_spara.peec
chk "T-net(L) Re S11" "$(getS S11 1)"  0.101123595 0.001
chk "T-net(L) Im S11" "$(getS S11 2)"  0.561797753 0.001
chk "T-net(L) Re S21" "$(getS S21 1)"  0.359550562 0.001
chk "T-net(L) Im S21" "$(getS S21 2)" -0.224719101 0.001
chk "T-net(L) Re S22" "$(getS S22 1)"  0.056179775 0.001
chk "T-net(L) Im S22" "$(getS S22 2)"  0.089887640 0.001
# 相反性 (非対称回路でも S12 = S21)
chk "T-net(L) S12=S21 Re" "$(getS S12 1)" "$(getS S21 1)" 0.001
chk "T-net(L) S12=S21 Im" "$(getS S12 2)" "$(getS S21 2)" 0.001

# Touchstone 出力の体裁 (2 ポートは 1 行 = 周波数 + 4 成分 x 実虚 = 9 列)
if [ ! -s "$WORK/peec.s2p" ]; then
	echo "*** peec.s2p not generated" >&2
	status=1
else
	awk '/^[^!#]/ {if (NF != 9) {printf "%-24s -> NG (columns=%d)\n", "Touchstone s2p format", NF; exit 1}}
	     END {printf "%-24s -> OK\n", "Touchstone s2p format"}' "$WORK/peec.s2p" || status=1
fi

# --- 混合モード S パラメータ (mixedmode)
# (au) 結合の無い非対称な 2 本の π 型回路 : 単端 S を ABCD 行列から組み、
#      Bockelman-Eisenstadt の定義式 (Sdd = (Spp - Spn - Snp + Snn)/2 など) で
#      混合モードの全成分を作って mixed.csv と比べる (コードの組替え行列は
#      使わない)。pass = 1 は対 1 だけを差動対にして port#3/#4 を単端のまま
#      通す版 (S(s3,d1) = (S31 - S32)/sqrt(2) など)。
mmatt() {
	awk -F, -v pass="$2" -v lb="$1" '
	function pinet(rp, rs,   y, a, b, c, den) {
		y = 1 / rp; a = 1 + (rs * y); b = rs; c = y * (2 + (rs * y));
		den = a + (b / Z0) + (c * Z0) + a;
		s21 = 2 / den; s11 = ((b / Z0) - (c * Z0)) / den
	}
	BEGIN {
		Z0 = 50; h = 1 / sqrt(2);
		for (i = 1; i <= 4; i++) for (j = 1; j <= 4; j++) S[i, j] = 0;
		pinet(150, 37.5); S[1, 1] = S[3, 3] = s11; S[1, 3] = S[3, 1] = s21;
		pinet(100, 100);  S[2, 2] = S[4, 4] = s11; S[2, 4] = S[4, 2] = s21;
		P[1] = 1; N[1] = 2; P[2] = 3; N[2] = 4;
		np = pass ? 1 : 2;
		for (i = 1; i <= np; i++) for (j = 1; j <= np; j++) {
			pp = S[P[i], P[j]]; pn = S[P[i], N[j]]; nq = S[N[i], P[j]]; nn = S[N[i], N[j]];
			E["d" i, "d" j] = (pp - pn - nq + nn) / 2;
			E["c" i, "d" j] = (pp - pn + nq - nn) / 2;
			E["d" i, "c" j] = (pp + pn - nq - nn) / 2;
			E["c" i, "c" j] = (pp + pn + nq + nn) / 2;
		}
		if (pass) {
			for (k = 3; k <= 4; k++) {
				E["s" k, "d1"] = (S[k, 1] - S[k, 2]) * h;
				E["s" k, "c1"] = (S[k, 1] + S[k, 2]) * h;
				E["d1", "s" k] = (S[1, k] - S[2, k]) * h;
				E["c1", "s" k] = (S[1, k] + S[2, k]) * h;
				for (l = 3; l <= 4; l++) E["s" k, "s" l] = S[k, l];
			}
		}
	}
	NR > 1 {
		key = $2 SUBSEP $3;
		if (!(key in E)) {bad++; next}
		d = $4 - E[key]; if (d < 0) d = -d; if (d > mx) mx = d;
		d = $5;          if (d < 0) d = -d; if (d > mx) mx = d;
		n++
	}
	END {
		ok = (n == 32) && (bad == 0) && (mx <= 1e-9);
		printf "%-24s entries=%d max|err|=%.3e -> %s (<= 1e-9)\n", lb, n, mx, ok ? "OK" : "NG";
		exit ok ? 0 : 1
	}' "$WORK/mixed.csv" || status=1
}
cp "$SRC/mm_attenuator.peec" "$WORK/"
run mm_attenuator.peec
mmatt "mixed-mode (2 pairs)" 0
sed 's/^mixedmode = .*/mixedmode = 1 2/' "$SRC/mm_attenuator.peec" > "$WORK/mm_attenuator_s.peec"
run mm_attenuator_s.peec
mmatt "mixed-mode (pair + s3/s4)" 1

# (av) 平衡負荷 : モードごとの入力インピーダンス Zd = R || 2Rg、Zc = Rg/2 を
#      基準 2 Z0 / Z0/2 で反射係数にしたものと比べる (基準抵抗の約束の番人)。
#      対称なので Scd11 = Sdc11 = 0。
cp "$SRC/mm_balanced.peec" "$WORK/"
run mm_balanced.peec
awk -F, 'BEGIN {
	Z0 = 50; R = 200; Rg = 200;
	zd = (R * 2 * Rg) / (R + (2 * Rg)); zc = Rg / 2;
	E["d1", "d1"] = (zd - (2 * Z0)) / (zd + (2 * Z0));
	E["c1", "c1"] = (zc - (Z0 / 2)) / (zc + (Z0 / 2));
	E["c1", "d1"] = 0; E["d1", "c1"] = 0
}
NR > 1 {
	key = $2 SUBSEP $3;
	if (!(key in E)) {bad++; next}
	d = $4 - E[key]; if (d < 0) d = -d; if (d > mx) mx = d;
	d = $5;          if (d < 0) d = -d; if (d > mx) mx = d;
	n++
}
END {
	ok = (n == 8) && (bad == 0) && (mx <= 1e-9);
	printf "%-24s Sdd11=1/7 Scc11=0.6 max|err|=%.3e -> %s (<= 1e-9)\n", "mixed-mode Zref (2Z0,Z0/2)", mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/mixed.csv" || status=1

# (aw) 地板上の対称な 2 本線路 (PEEC) : 鏡映対称なのでモード変換が無いこと、
#      相反性、組替えの直交性 (sum |S_mm|^2 = sum |S|^2、peec.s4p と比較)。
cp "$SRC/mm_twinline.peec" "$WORK/"
run mm_twinline.peec
awk -F, 'NR > 1 {
	a = sqrt(($4 * $4) + ($5 * $5)); if (a > smax) smax = a;
	if (substr($2, 1, 1) != substr($3, 1, 1)) {if (a > cmax) cmax = a; nc++}
	v[$1, $2, $3, 1] = $4; v[$1, $2, $3, 2] = $5; f[$1] = 1
}
END {
	for (q in f) {
		split("d c", t, " ");
		for (m = 1; m <= 2; m++) {
			x = v[q, t[m] "2", t[m] "1", 1] - v[q, t[m] "1", t[m] "2", 1];
			y = v[q, t[m] "2", t[m] "1", 2] - v[q, t[m] "1", t[m] "2", 2];
			e = sqrt((x * x) + (y * y)); if (e > rmax) rmax = e
		}
	}
	rel = cmax / smax;
	ok1 = (nc == 32) && (rel <= 1e-9);
	ok2 = (rmax <= 1e-9);
	printf "%-24s max|Scd,Sdc|/max|S|=%.3e -> %s (<= 1e-9)\n", "twinline no conversion", rel, ok1 ? "OK" : "NG";
	printf "%-24s max|S21-S12| (dd, cc)=%.3e -> %s (<= 1e-9)\n", "twinline reciprocity", rmax, ok2 ? "OK" : "NG";
	exit (ok1 && ok2) ? 0 : 1
}' "$WORK/mixed.csv" || status=1
# 単端 S のノルム (Touchstone 4 ポート : 周波数行 + 継続行 3 本、各 4 成分)。
# peec.s4p は有効 10 桁 (%.9e) で書かれるので、比較の精度はその丸め (~1e-10)
# で決まる : 判定は相対 1e-8 (組替えが壊れればノルムは O(1) で変わる)
awk '/^[!#]/ {next}
FNR == NR {
	if ($0 !~ /^ /) {k++; i0 = 2} else i0 = 1;
	for (i = i0; i < NF; i += 2) se[k] += ($i * $i) + ($(i + 1) * $(i + 1));
	next
}
FNR > 1 {
	split($0, c, ",");
	if (c[1] != last) {m++; last = c[1]}
	sm[m] += (c[4] * c[4]) + (c[5] * c[5])
}
END {
	for (j = 1; j <= k; j++) {
		d = (sm[j] - se[j]) / se[j]; if (d < 0) d = -d; if (d > mx) mx = d
	}
	ok = (k == 4) && (m == 4) && (mx <= 1e-8);
	printf "%-24s freqs=%d max rel diff=%.3e -> %s (<= 1e-8)\n", "twinline norm preserved", k, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/peec.s4p" "$WORK/mixed.csv" || status=1
# 非対称版 (線 2 の半径 0.5 -> 0.3 mm) : モード変換が丸め誤差よりはるかに大きく
# 出ること (対称版の判定が自明に通っているのではないことの確認)
sed 's/^\(wire = 0 -0.005 .*\) 5e-4 /\1 3e-4 /' "$SRC/mm_twinline.peec" > "$WORK/mm_twinline_asym.peec"
run mm_twinline_asym.peec
awk -F, 'NR > 1 {
	a = sqrt(($4 * $4) + ($5 * $5)); if (a > smax) smax = a;
	if (substr($2, 1, 1) != substr($3, 1, 1) && (a > cmax)) cmax = a
}
END {
	rel = cmax / smax; ok = (rel >= 1e-3);
	printf "%-24s max|Scd,Sdc|/max|S|=%.3e -> %s (>= 1e-3)\n", "twinline asym converts", rel, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/mixed.csv" || status=1

# 書き間違いは拒否されること : 奇数個のポート番号、範囲外、重複、
# 対内の基準抵抗の不一致
nbad=0
for mm in "mixedmode = 1 2 3" "mixedmode = 1 5" "mixedmode = 1 2 2 3"; do
	sed "s/^mixedmode = .*/$mm/" "$SRC/mm_attenuator.peec" > "$WORK/mm_bad.peec"
	if (cd "$WORK" && "$PEEC" -n 1 mm_bad.peec > mm_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
done
sed 's/^port = 2 0 50/port = 2 0 75/' "$SRC/mm_attenuator.peec" > "$WORK/mm_bad.peec"
if (cd "$WORK" && "$PEEC" -n 1 mm_bad.peec > mm_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
if [ "$nbad" -eq 4 ]; then
	printf "%-24s -> OK (4/4 malformed inputs rejected)\n" "mixedmode parser guard"
else
	printf "%-24s -> NG (%d/4 malformed inputs rejected)\n" "mixedmode parser guard" "$nbad" >&2
	status=1
fi

echo "--- transmission line (tline)"
# (az) 伝送線路 : 進行波の関係 (Branin) で MNA に組んだ線路を、tan / tanh を使う
#      教科書の入力インピーダンス式・整合線路の S・時間領域の遅延と比べる。
#      tlzin <損失dB> : zin.csv と Zin = Z0 (ZL + Z0 tanh γl)/(Z0 + ZL tanh γl)
#      (Z0 = 50, ZL = 100, td = 1 ns, γl = L ln10/20 + j 2π f td) の最大相対誤差。
#      tanh は θ = π/2 で発散するので、分子分母に cosh γl を掛けた
#      Zin = Z0 (ZL ch + Z0 sh)/(Z0 ch + ZL sh) (ch = cosh γl、sh = sinh γl) で組む
#      (gawk は 0 除算で停止し、mawk は NaN を黙って比較から外す)
tlzin() {
	awk -F, -v L="$1" 'NR > 1 {
		PI = atan2(0, -1); z0 = 50; zl = 100;
		x = L * log(10) / 20; y = 2 * PI * $2 * 1e-9;
		cx = (exp(x) + exp(-x)) / 2; sx = (exp(x) - exp(-x)) / 2;
		chr = cx * cos(y); chi = sx * sin(y); shr = sx * cos(y); shi = cx * sin(y);
		nr = (zl * chr) + (z0 * shr); ni = (zl * chi) + (z0 * shi);
		dr = (z0 * chr) + (zl * shr); di = (z0 * chi) + (zl * shi); dd = (dr * dr) + (di * di);
		er = z0 * ((nr * dr) + (ni * di)) / dd; ei = z0 * ((ni * dr) - (nr * di)) / dd;
		e = sqrt((($3 - er) ^ 2) + (($4 - ei) ^ 2)) / sqrt((er * er) + (ei * ei)); if (!(e <= mx)) mx = e; n++
	} END {printf "%d %.3e\n", n, mx}' "$csv"
}
cp "$SRC/tline_term.peec" "$WORK/"
run tline_term.peec
chk "tline lambda/4 Zin" "$(awk -F, 'NR == 3 {print $3}' "$csv")" 25 1e-9
set -- $(tlzin 0)
awk -v n="$1" -v e="$2" 'BEGIN {
	ok = (n == 5) && (e <= 1e-8);
	printf "%-24s freqs=%d max rel err=%.3e -> %s (<= 1e-8)\n", "tline Zin (lossless)", n, e, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
sed 's/^tline = 1 0 2 0 50 1e-9$/tline = 1 0 2 0 50 1e-9 2/' "$SRC/tline_term.peec" > "$WORK/tline_term_loss.peec"
run tline_term_loss.peec
set -- $(tlzin 2)
awk -v n="$1" -v e="$2" 'BEGIN {
	ok = (n == 5) && (e <= 1e-8);
	printf "%-24s freqs=%d max rel err=%.3e -> %s (<= 1e-8)\n", "tline Zin (2 dB loss)", n, e, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

# 整合線路 : S11 = S22 = 0、S21 = S12 = a e^{-j 2π f td} (a = 10^(-3/20)、td = 2 ns)
cp "$SRC/tline_matched.peec" "$WORK/"
run tline_matched.peec
awk 'NF == 9 && $1 !~ /^[!#]/ {
	PI = atan2(0, -1); a = exp(-3 * log(10) / 20); ph = 2 * PI * $1 * 2e-9;
	er = a * cos(ph); ei = -a * sin(ph);
	d = sqrt(($2 ^ 2) + ($3 ^ 2) + ($8 ^ 2) + ($9 ^ 2) + (($4 - er) ^ 2) + (($5 - ei) ^ 2) + (($6 - er) ^ 2) + (($7 - ei) ^ 2));
	if (!(d <= mx)) mx = d; n++
} END {
	ok = (n == 10) && (mx <= 1e-9);
	printf "%-24s freqs=%d max|S-S_exact|=%.3e -> %s (<= 1e-9)\n", "tline matched S (3 dB)", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/peec.s2p" || status=1

# TDR : y(t) = Γ x(t - 2 td)、Γ = 0.5、2 td = 2.5 ns = 32 dt (循環)
cp "$SRC/tline_tdr.peec" "$WORK/"
run tline_tdr.peec
awk -F, '$1 == "X" {x[nx++] = $5} $1 == "S" {y[ny++] = $5}
END {
	for (k = 0; k < ny; k++) {d = y[k] - (0.5 * x[(k - 32 + nx) % nx]); if (d < 0) d = -d; if (!(d <= mx)) mx = d}
	ok = (nx == 128) && (ny == 128) && (mx <= 1e-9);
	printf "%-24s max|y-G x(t-2td)|=%.3e -> %s (<= 1e-9)\n", "tline TDR delay", mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/tran.csv" || status=1

# PEEC 構造との接続 : 半波長ダイポールを線路 (Z0 = 50、td = 1 ns) の先で測ると
#   Zin = Z0 (Zd + j Z0 tan θ)/(Z0 + j Zd tan θ)、Zd は線路なしのダイポールの Zin
# (容量性 + 遅延の PEEC に浮いた端子対で繋ぐ : 端子電流は行き帰りで等しいので
#  総電荷の保存を壊さない)
cp "$SRC/dipole_halfwave.peec" "$WORK/"
run dipole_halfwave.peec
cp "$csv" "$WORK/zin_tl_dip0.csv"
sed 's/^port = 1 2 50$/port = 10 0 50\ntline = 10 0 1 2 50 1e-9/' "$SRC/dipole_halfwave.peec" > "$WORK/tline_dipole.peec"
run tline_dipole.peec
cp "$csv" "$WORK/zin_tl_dip.csv"
paste -d, "$WORK/zin_tl_dip0.csv" "$WORK/zin_tl_dip.csv" | awk -F, 'NR > 1 {
	PI = atan2(0, -1); z0 = 50; th = 2 * PI * $2 * 1e-9; c = cos(th); s = sin(th);
	# Zin = Z0 (Zd cos θ + j Z0 sin θ)/(Z0 cos θ + j Zd sin θ) (tan の発散を避ける形)
	nr = $3 * c; ni = ($4 * c) + (z0 * s); dr = (z0 * c) - ($4 * s); di = $3 * s; dd = (dr * dr) + (di * di);
	er = z0 * ((nr * dr) + (ni * di)) / dd; ei = z0 * ((ni * dr) - (nr * di)) / dd;
	e = sqrt((($10 - er) ^ 2) + (($11 - ei) ^ 2)) / sqrt((er * er) + (ei * ei)); if (!(e <= mx)) mx = e; n++
} END {
	ok = (n == 13) && (mx <= 1e-7);
	printf "%-24s freqs=%d max rel err=%.3e -> %s (<= 1e-7)\n", "tline-fed dipole", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

# 圧縮経路 : 線路の端子電流は前処理の回路側 (Schur 補元) に入る。近似が入らない
# 規模なので密経路とビット単位で一致する (不変条件 16)
sed 's/^end$/compression = 1\nend/' "$WORK/tline_dipole.peec" > "$WORK/tline_dipole_c.peec"
run tline_dipole_c.peec
paste -d, "$WORK/zin_tl_dip.csv" "$csv" | awk -F, 'NR > 1 {
	e = sqrt((($3 - $10) ^ 2) + (($4 - $11) ^ 2)) / sqrt(($3 * $3) + ($4 * $4)); if (!(e <= mx)) mx = e; n++
} END {
	ok = (n == 13) && (mx <= 1e-12);
	printf "%-24s max rel diff=%.3e -> %s (<= 1e-12)\n", "tline compress = dense", mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1

# 書き間違いは拒否されること : 語の不足、Z0 <= 0、遅延 <= 0、損失 < 0、
# 端子対の 2 ノードが同一
nbad=0
for tl in "tline = 1 0 2 0 50" "tline = 1 0 2 0 0 1e-9" "tline = 1 0 2 0 50 -1e-9" \
          "tline = 1 0 2 0 50 1e-9 -3" "tline = 1 1 2 0 50 1e-9"; do
	sed "s/^tline = .*/$tl/" "$SRC/tline_term.peec" > "$WORK/tline_bad.peec"
	if (cd "$WORK" && "$PEEC" -n 1 tline_bad.peec > tline_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
done
if [ "$nbad" -eq 5 ]; then
	printf "%-24s -> OK (5/5 malformed inputs rejected)\n" "tline parser guard"
else
	printf "%-24s -> NG (%d/5 malformed inputs rejected)\n" "tline parser guard" "$nbad" >&2
	status=1
fi

# (bd) RLGC 線路 (tline ... rlgc) : 電信方程式の Zin (複素 Z0・γ)、集中定数の
#      梯子 (独立なモデル)、無損失の rlgc = Z0/遅延の形
tlrlgc() {
	awk -F, -v len=0.5 -v r="$1" -v l=2.5e-7 -v g="$2" -v c=1e-10 -v rs="$3" -v tand="$4" -v rsx="${5:-0}" -v zl=100 '
	function csq(ar, ai,   m, a) {m = sqrt(sqrt((ar * ar) + (ai * ai))); a = atan2(ai, ar) / 2; SR = m * cos(a); SI = m * sin(a)}
	NR > 1 {
		PI = atan2(0, -1); f = $2; w = 2 * PI * f;
		zr = r + (rs * sqrt(f)); zi = (w * l) + (rsx * rs * sqrt(f)); yr = g + (w * c * tand); yi = w * c;
		yy = (yr * yr) + (yi * yi); qr = ((zr * yr) + (zi * yi)) / yy; qi = ((zi * yr) - (zr * yi)) / yy;
		csq(qr, qi); z0r = SR; z0i = SI;
		csq((zr * yr) - (zi * yi), (zr * yi) + (zi * yr)); x = SR * len; y = SI * len;
		cx = (exp(x) + exp(-x)) / 2; sx = (exp(x) - exp(-x)) / 2;
		chr = cx * cos(y); chi = sx * sin(y); shr = sx * cos(y); shi = cx * sin(y);
		nr = (zl * chr) + ((z0r * shr) - (z0i * shi)); ni = (zl * chi) + ((z0r * shi) + (z0i * shr));
		dr = ((z0r * chr) - (z0i * chi)) + (zl * shr); di = ((z0r * chi) + (z0i * chr)) + (zl * shi);
		tr = (z0r * nr) - (z0i * ni); ti = (z0r * ni) + (z0i * nr); dd = (dr * dr) + (di * di);
		er = ((tr * dr) + (ti * di)) / dd; ei = ((ti * dr) - (tr * di)) / dd;
		e = sqrt((($3 - er) ^ 2) + (($4 - ei) ^ 2)) / sqrt((er * er) + (ei * ei)); if (!(e <= mx)) mx = e; n++
	} END {printf "%d %.3e\n", n, mx}' "$csv"
}
cp "$SRC/tline_rlgc.peec" "$WORK/"
run tline_rlgc.peec
set -- $(tlrlgc 5 1e-4 1e-3 0.01)
awk -v n="$1" -v e="$2" 'BEGIN {
	ok = (n == 5) && (e <= 1e-8);
	printf "%-24s freqs=%d max rel err=%.3e -> %s (<= 1e-8)\n", "tline rlgc Zin", n, e, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# 梯子 : T 形 N 段 (直列 R/2·L/2、並列 G·C)。Rs = tanδ = 0 の分布定数と比べる
sed -e 's/ 1e-10 1e-3 0.01$/ 1e-10/' -e 's/^frequency = .*/frequency = 1e6 2e8 4/' "$SRC/tline_rlgc.peec" > "$WORK/tline_rlgc0.peec"
run tline_rlgc0.peec
cp "$csv" "$WORK/zin_rlgc0.csv"
for N in 32 64; do
	awk -v N="$N" 'BEGIN {
		len = 0.5; R = 5; L = 2.5e-7; G = 1e-4; C = 1e-10; d = len / N;
		print "OpenPEEC 1 0"; print "title = RLGC ladder (T sections)";
		for (k = 0; k < N; k++) {
			a = 1 + (4 * k); x = a + 1; cc = a + 2; y = a + 3; b = a + 4;
			printf "resistor = %d %d %.15g\n", a, x, R * d / 2;
			printf "inductor = L%da %d %d %.15g\n", k, x, cc, L * d / 2;
			printf "inductor = L%db %d %d %.15g\n", k, cc, y, L * d / 2;
			printf "resistor = %d %d %.15g\n", y, b, R * d / 2;
			printf "capacitor = %d 0 %.15g\n", cc, C * d;
			printf "resistor = %d 0 %.15g\n", cc, 1 / (G * d);
		}
		printf "resistor = %d 0 100\n", 1 + (4 * N);
		print "port = 1 0 50"; print "frequency = 1e6 2e8 4"; print "end";
	}' > "$WORK/tline_ladder$N.peec"
	run "tline_ladder$N.peec"
	lerr=$(paste -d, "$WORK/zin_rlgc0.csv" "$csv" | awk -F, 'NR > 1 {
		e = sqrt((($3 - $10) ^ 2) + (($4 - $11) ^ 2)) / sqrt(($3 ^ 2) + ($4 ^ 2)); if (!(e <= mx)) mx = e
	} END {printf "%.6e", mx}')
	if [ "$N" = 32 ]; then l32=$lerr; else l64=$lerr; fi
done
awk -v a="$l32" -v b="$l64" 'BEGIN {
	ok = (b <= 1e-3) && (a >= 3 * b);
	printf "%-24s err(64)=%.3e err(32)/err(64)=%.2f -> %s (<= 1e-3, >= 3)\n", "tline rlgc vs ladder", b, a / b, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# 無損失の rlgc (Z0 = √(L/C) = 50、td = l √(LC) = 1 ns) = Z0/遅延の形
cp "$SRC/tline_term.peec" "$WORK/"
run tline_term.peec
cp "$csv" "$WORK/zin_tl_z0td.csv"
sed 's/^tline = 1 0 2 0 50 1e-9$/tline = 1 0 2 0 rlgc 0.2 0 2.5e-7 0 1e-10/' "$SRC/tline_term.peec" > "$WORK/tline_term_rlgc.peec"
run tline_term_rlgc.peec
paste -d, "$WORK/zin_tl_z0td.csv" "$csv" | awk -F, 'NR > 1 {
	e = sqrt((($3 - $10) ^ 2) + (($4 - $11) ^ 2)) / sqrt(($3 ^ 2) + ($4 ^ 2)); if (!(e <= mx)) mx = e; n++
} END {
	ok = (n == 5) && (mx <= 1e-12);
	printf "%-24s freqs=%d max rel diff=%.3e -> %s (<= 1e-12)\n", "tline rlgc = Z0/td", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
nbad=0
for tl in "tline = 1 0 2 0 rlgc 0.5 5 2.5e-7 1e-4" "tline = 1 0 2 0 rlgc 0.5 5 0 1e-4 1e-10" \
          "tline = 1 0 2 0 rlgc 0.5 5 2.5e-7 1e-4 0" "tline = 1 0 2 0 rlgc 0.5 -5 2.5e-7 1e-4 1e-10"; do
	sed "s/^tline = .*/$tl/" "$SRC/tline_rlgc.peec" > "$WORK/tline_bad.peec"
	if (cd "$WORK" && "$PEEC" -n 1 tline_bad.peec > tline_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
done
if [ "$nbad" -eq 4 ]; then
	printf "%-24s -> OK (4/4 malformed inputs rejected)\n" "tline rlgc parser guard"
else
	printf "%-24s -> NG (%d/4 malformed inputs rejected)\n" "tline rlgc parser guard" "$nbad" >&2
	status=1
fi

# (by) 同軸線路 (tline ... coax) と rlgc の内部リアクタンス。tline_coax.peec の先頭コメント (1) - (6)
# tlcoax <zl> <mode> : mode = ode なら導体の場の方程式の Runge-Kutta 解、dc なら低周波の教科書の
#      R・L を電信方程式に入れて zin.csv と比べる。出力は 点数、Zin の相対誤差、Xin の相対誤差
tlcoax() {
	awk -F, -v zl="$1" -v mode="$2" -v len=10 -v a=0.45e-3 -v b=1.47e-3 -v c=1.6e-3 -v s1=5.8e7 -v s2=3e7 -v er0=2.25 -v tand=4e-4 '
	function der(r, sg) { dEr = -W * MU * ui / r; dEi = W * MU * ur / r; dur = sg * r * Er; dui = sg * r * Ei }
	function surf(r0, r1, sg, n,   h, k, r, a1,a2,a3,a4,b1,b2,b3,b4,c1,c2,c3,c4,d1,d2,d3,d4,E0,E1,u0,u1) {
		Er = 1; Ei = 0; ur = 0; ui = 0; h = (r1 - r0) / n;
		for (k = 0; k < n; k++) {
			r = r0 + (k * h); E0 = Er; E1 = Ei; u0 = ur; u1 = ui;
			if (r > 0) der(r, sg); else { dEr = dEi = dur = dui = 0 }
			a1 = dEr; b1 = dEi; c1 = dur; d1 = dui;
			Er = E0 + h * a1 / 2; Ei = E1 + h * b1 / 2; ur = u0 + h * c1 / 2; ui = u1 + h * d1 / 2; der(r + h / 2, sg);
			a2 = dEr; b2 = dEi; c2 = dur; d2 = dui;
			Er = E0 + h * a2 / 2; Ei = E1 + h * b2 / 2; ur = u0 + h * c2 / 2; ui = u1 + h * d2 / 2; der(r + h / 2, sg);
			a3 = dEr; b3 = dEi; c3 = dur; d3 = dui;
			Er = E0 + h * a3; Ei = E1 + h * b3; ur = u0 + h * c3; ui = u1 + h * d3; der(r + h, sg);
			a4 = dEr; b4 = dEi; c4 = dur; d4 = dui;
			Er = E0 + h * (a1 + 2 * a2 + 2 * a3 + a4) / 6; Ei = E1 + h * (b1 + 2 * b2 + 2 * b3 + b4) / 6;
			ur = u0 + h * (c1 + 2 * c2 + 2 * c3 + c4) / 6; ui = u1 + h * (d1 + 2 * d2 + 2 * d3 + d4) / 6;
		}
		k = 2 * PI * ((ur * ur) + (ui * ui)); if (h < 0) k = -k;
		ZR = ((Er * ur) + (Ei * ui)) / k; ZI = ((Ei * ur) - (Er * ui)) / k;
	}
	function csq(ar, ai,   m, t) {m = sqrt(sqrt((ar * ar) + (ai * ai))); t = atan2(ai, ar) / 2; SR = m * cos(t); SI = m * sin(t)}
	BEGIN {PI = atan2(0, -1); MU = 4e-7 * PI; C0 = 299792458}
	NR > 1 {
		W = 2 * PI * $2; lr = log(b / a); l = MU * lr / (2 * PI); cc = 2 * PI * er0 / (C0 * C0 * MU * lr);
		if (mode == "ode") { surf(0, a, s1, 4000); zr = ZR; zi = ZI; surf(c, b, s2, 4000); zr += ZR; zi += ZI + (W * l) }
		else {
			d = (c * c) - (b * b); zr = (1 / (s1 * PI * a * a)) + (1 / (s2 * PI * d));
			zi = W * (l + ((MU / (2 * PI)) * (0.25 + ((c ^ 4) * log(c / b) / (d * d)) - (((3 * c * c) - (b * b)) / (4 * d)))))
		}
		yr = W * cc * tand; yi = W * cc;
		yy = (yr * yr) + (yi * yi); qr = ((zr * yr) + (zi * yi)) / yy; qi = ((zi * yr) - (zr * yi)) / yy;
		csq(qr, qi); z0r = SR; z0i = SI;
		csq((zr * yr) - (zi * yi), (zr * yi) + (zi * yr)); x = SR * len; y = SI * len;
		cx = (exp(x) + exp(-x)) / 2; sx = (exp(x) - exp(-x)) / 2;
		chr = cx * cos(y); chi = sx * sin(y); shr = sx * cos(y); shi = cx * sin(y);
		nr = (zl * chr) + ((z0r * shr) - (z0i * shi)); ni = (zl * chi) + ((z0r * shi) + (z0i * shr));
		dr = ((z0r * chr) - (z0i * chi)) + (zl * shr); di = ((z0r * chi) + (z0i * chr)) + (zl * shi);
		tr = (z0r * nr) - (z0i * ni); ti = (z0r * ni) + (z0i * nr); dd = (dr * dr) + (di * di);
		wr = ((tr * dr) + (ti * di)) / dd; wi = ((ti * dr) - (tr * di)) / dd;
		e = sqrt((($3 - wr) ^ 2) + (($4 - wi) ^ 2)) / sqrt((wr * wr) + (wi * wi)); if (!(e <= mx)) mx = e;
		e = ($4 / wi) - 1; if (e < 0) e = -e; if (!(e <= mi)) mi = e; n++
	} END {printf "%d %.3e %.3e\n", n, mx, mi}' "$csv"
}
# tlok <label> <点数> <期待の点数> <誤差> <許容>
tlok() {
	awk -v lb="$1" -v n="$2" -v n0="$3" -v e="$4" -v t="$5" 'BEGIN {
		ok = (n == n0) && (e != "") && (e + 0 <= t + 0);
		printf "%-24s freqs=%d max rel err=%.3e -> %s (<= %g)\n", lb, n, e, ok ? "OK" : "NG", t; exit ok ? 0 : 1
	}' || status=1
}
cp "$SRC/tline_coax.peec" "$WORK/"
run tline_coax.peec
set -- $(tlcoax 100 ode)
tlok "tline coax Zin" "$1" 6 "$2" 1e-7
sed -e 's/^resistor = 2 0 100$/resistor = 2 0 1e-3/' -e 's/^frequency = .*/frequency = 100 100 0/' "$SRC/tline_coax.peec" > "$WORK/tline_coax_dc.peec"
run tline_coax_dc.peec
set -- $(tlcoax 1e-3 dc)
tlok "tline coax low-f L" "$1" 1 "$3" 1e-5
sed 's/^frequency = .*/frequency = 1e8 1e9 9/' "$SRC/tline_coax.peec" > "$WORK/tline_coax_hf.peec"
run tline_coax_hf.peec
cp "$csv" "$WORK/zin_coax_hf.csv"
tlhf="$(awk 'BEGIN {
	PI = atan2(0, -1); MU = 4e-7 * PI; C0 = 299792458; a = 0.45e-3; b = 1.47e-3; s1 = 5.8e7; s2 = 3e7; lr = log(b / a);
	printf "tline = 1 0 2 0 rlgc 10 %.15g %.15g 0 %.15g %.15g 4e-4 1", ((1 / (s1 * a * a)) - (1 / (s2 * b * b))) / (4 * PI), MU * lr / (2 * PI),
		2 * PI * 2.25 / (C0 * C0 * MU * lr), sqrt(PI * MU) * ((1 / (a * sqrt(s1))) + (1 / (b * sqrt(s2)))) / (2 * PI)
}')"
sed "s/^tline = .*/$tlhf/" "$WORK/tline_coax_hf.peec" > "$WORK/tline_coax_hf2.peec"
run tline_coax_hf2.peec
set -- $(paste -d, "$WORK/zin_coax_hf.csv" "$csv" | awk -F, 'NR > 1 {
	e = sqrt((($3 - $10) ^ 2) + (($4 - $11) ^ 2)) / sqrt(($3 ^ 2) + ($4 ^ 2)); if (!(e <= mx)) mx = e; n++
} END {printf "%d %.3e\n", n, mx}')
tlok "tline coax = rlgc (HF)" "$1" 10 "$2" 1e-5
sed 's/ 1e-3 0.01$/ 1e-3 0.01 1/' "$SRC/tline_rlgc.peec" > "$WORK/tline_rlgcx.peec"
run tline_rlgcx.peec
set -- $(tlrlgc 5 1e-4 1e-3 0.01 1)
tlok "tline rlgc skin L" "$1" 5 "$2" 1e-8
for x in 0 1; do
	printf 'OpenPEEC 1 0\ntitle = skin-effect line, transmission\ntransient = 1\ntline = 1 0 2 0 rlgc 1 0 2.5e-7 0 1e-10 1e-3 0 %d\nport = 1 0 50\nport = 2 0 50\nfrequency = 2e7 2.048e10 1023\nend\n' "$x" > "$WORK/tline_causal.peec"
	run tline_causal.peec
	tlp=$(awk -F, '($1 == "S") && ($2 == 2) && ($3 == 1) {v = ($5 < 0) ? -$5 : $5; if (v > pk) pk = v; if (($4 < 4.7e-9) && (v > pre)) pre = v}
		END {printf "%.3e", (pk > 0.4) ? (pre / pk) : 1}' "$WORK/tran.csv")
	if [ "$x" = 0 ]; then tlp0=$tlp; else tlp1=$tlp; fi
done
awk -v a="$tlp0" -v b="$tlp1" 'BEGIN {
	ok = (b + 0 <= 2e-3) && (a + 0 >= 5 * b);
	printf "%-24s precursor/peak R only=%s, R + jX=%s -> %s (<= 2e-3, ratio >= 5)\n", "tline skin causality", a, b, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' || status=1
run tline_rlgc.peec
cp "$csv" "$WORK/zin_rlgc_def.csv"
sed 's/ 1e-3 0.01$/ 1e-3 0.01 0/' "$SRC/tline_rlgc.peec" > "$WORK/tline_rlgcx0.peec"
run tline_rlgcx0.peec
tlbad=0
cmp -s "$csv" "$WORK/zin_rlgc_def.csv" || tlbad=1
for tl in "coax 10 0.45e-3 1.47e-3 1.6e-3" "coax 10 1.5e-3 1.47e-3 1.6e-3 5.8e7" "coax 10 0.45e-3 1.47e-3 1.4e-3 5.8e7" \
          "coax 10 0.45e-3 1.47e-3 1.6e-3 0" "coax 10 0.45e-3 1.47e-3 1.6e-3 5.8e7 0.5" "coax 10 0.45e-3 1.47e-3 1.6e-3 5.8e7 2 0 -1" \
          "rlgc 0.5 5 2.5e-7 1e-4 1e-10 1e-3 0.01 2"; do
	sed "s/^tline = .*/tline = 1 0 2 0 $tl/" "$SRC/tline_coax.peec" > "$WORK/tline_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 tline_bad.peec > tline_bad.out 2>&1) && tlbad=1
	grep -q 'tline' "$WORK/tline_bad.out" || tlbad=1
done
if [ "$tlbad" = 0 ]; then
	printf "%-24s -> OK (skin L = 0 is the default, 7/7 malformed inputs rejected)\n" "tline coax guard"
else
	printf "%-24s -> NG\n" "tline coax guard" >&2
	status=1
fi

# (bz) 多導体の伝送線路 (mtl)。mtl_line.peec の先頭コメント (1) - (5)
# mtlnum <Touchstone> : コメントを除いた数値を 1 行 1 個で
mtlnum() { awk '/^[!#]/ {next} {for (i = 1; i <= NF; i++) print $i}' "$1"; }
cp "$SRC/mtl_line.peec" "$WORK/"
run mtl_line.peec
set -- $(mtlnum "$WORK/peec.s6p" | awk '
	function tri(m, s,   i, j, k, t) {split(s, t, " "); k = 0; for (i = 1; i <= 3; i++) for (j = 1; j <= i; j++) m[i,j] = m[j,i] = t[++k]}
	# (d1..d6) = d/dz (V1..3, I1..3)。x = 実部、y = 虚部
	function der(x, y, dx, dy,   i, j) {
		for (i = 1; i <= 3; i++) {
			dx[i] = dy[i] = dx[i+3] = dy[i+3] = 0;
			for (j = 1; j <= 3; j++) {
				dx[i] -= (zr[i,j] * x[j+3]) - (zi[i,j] * y[j+3]); dy[i] -= (zr[i,j] * y[j+3]) + (zi[i,j] * x[j+3]);
				dx[i+3] -= (yr[i,j] * x[j]) - (yi[i,j] * y[j]); dy[i+3] -= (yr[i,j] * y[j]) + (yi[i,j] * x[j]);
			}
		}
	}
	BEGIN {
		PI = atan2(0, -1); N = 500; h = 0.5 / N; q = sqrt(50);
		tri(L, "3.5e-7 7e-8 4e-7 2e-8 9e-8 3e-7"); tri(C, "1.2e-10 -1.5e-11 1e-10 -2e-12 -2e-11 1.4e-10");
		tri(R, "5 0.5 8 0.5 0.5 3"); tri(T, "1e-3 1e-4 2e-3 5e-5 1e-4 8e-4"); tri(G, "1e-4 -1e-5 1e-4 0 -1e-5 2e-4");
	}
	{v[(NR - 1) % 73] = $1}
	(NR % 73) == 0 {
		w = 2 * PI * v[0]; nf++;
		for (i = 1; i <= 3; i++) for (j = 1; j <= 3; j++) {
			s = T[i,j] * sqrt(v[0]); zr[i,j] = R[i,j] + s; zi[i,j] = s + (w * L[i,j]);
			yr[i,j] = G[i,j] + (0.01 * w * C[i,j]); yi[i,j] = w * C[i,j]
		}
		for (k = 1; k <= 6; k++) {
			for (i = 1; i <= 6; i++) {
				p = 1 + (2 * (((i - 1) * 6) + k - 1)); br = v[p]; bi = v[p+1]; a = (i == k) ? 1 : 0;
				if (i <= 3) {x[i] = q * (a + br); y[i] = q * bi; x[i+3] = (a - br) / q; y[i+3] = -bi / q}
				else {ex[i-3] = q * (a + br); ey[i-3] = q * bi; ex[i] = (br - a) / q; ey[i] = bi / q}
			}
			for (n = 0; n < N; n++) {
				der(x, y, a1, b1);
				for (i = 1; i <= 6; i++) {X[i] = x[i] + (h * a1[i] / 2); Y[i] = y[i] + (h * b1[i] / 2)} der(X, Y, a2, b2);
				for (i = 1; i <= 6; i++) {X[i] = x[i] + (h * a2[i] / 2); Y[i] = y[i] + (h * b2[i] / 2)} der(X, Y, a3, b3);
				for (i = 1; i <= 6; i++) {X[i] = x[i] + (h * a3[i]); Y[i] = y[i] + (h * b3[i])} der(X, Y, a4, b4);
				for (i = 1; i <= 6; i++) {
					x[i] += h * (a1[i] + (2 * a2[i]) + (2 * a3[i]) + a4[i]) / 6;
					y[i] += h * (b1[i] + (2 * b2[i]) + (2 * b3[i]) + b4[i]) / 6
				}
			}
			# √50 の電力波の大きさに揃えて比べる
			for (i = 1; i <= 6; i++) {
				e = sqrt(((x[i] - ex[i]) ^ 2) + ((y[i] - ey[i]) ^ 2)) * ((i <= 3) ? (1 / q) : q); if (!(e <= mx)) mx = e
			}
		}
	} END {printf "%d %.3e\n", nf, mx}')
tlok "mtl S vs telegrapher" "$1" 5 "$2" 1e-7
# (2) 対称な 2 本 = 偶 / 奇モードの線路 2 本
mtlhd='OpenPEEC 1 0\ntitle = symmetric pair\n%s\nport = 1 0 50\nport = 2 0 50\n%sfrequency = 1e6 1e9 6 log\nend\n'
printf "$mtlhd" 'mtl = 0.5 0 0 1 3 2 4
mtl_l = 3.5e-7 7e-8 3.5e-7
mtl_c = 1.2e-10 -1.5e-11 1.2e-10
mtl_r = 5 0.5 5
mtl_rs = 1e-3 1e-4 1e-3
mtl_g = 1e-4 -1e-5 1e-4
mtl_tand = 0.01' 'port = 3 0 50
port = 4 0 50
' > "$WORK/mtl_pair.peec"
printf "$mtlhd" 'tline = 1 0 2 0 rlgc 0.5 5.5 4.2e-7 9e-5 1.05e-10 1.1e-3 0.01 1' '' > "$WORK/mtl_even.peec"
printf "$mtlhd" 'tline = 1 0 2 0 rlgc 0.5 4.5 2.8e-7 1.1e-4 1.35e-10 9e-4 0.01 1' '' > "$WORK/mtl_odd.peec"
run mtl_even.peec
mtlnum "$WORK/peec.s2p" > "$WORK/mtl_even.txt"
run mtl_odd.peec
mtlnum "$WORK/peec.s2p" > "$WORK/mtl_odd.txt"
run mtl_pair.peec
mtlnum "$WORK/peec.s4p" > "$WORK/mtl_pair.txt"
set -- $(awk -v fe="$WORK/mtl_even.txt" -v fo="$WORK/mtl_odd.txt" '
	FILENAME == fe {e[ne++] = $1; next}
	FILENAME == fo {o[no++] = $1; next}
	{v[nv++] = $1}
	END {
		for (k = 0; (33 * k) < nv; k++) {
			for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) for (c = 0; c < 2; c++) {
				# i / 2 = 端、i % 2 = 導体
				far = ((i < 2) != (j < 2)); p = (9 * k) + 1 + (far ? 2 : 0) + c;
				w = (e[p] + (((i % 2) == (j % 2)) ? o[p] : -o[p])) / 2;
				d = v[(33 * k) + 1 + (2 * ((4 * i) + j)) + c] - w; if (d < 0) d = -d; if (!(d <= mx)) mx = d
			}
		}
		printf "%d %.3e\n", k, mx
	}' "$WORK/mtl_even.txt" "$WORK/mtl_odd.txt" "$WORK/mtl_pair.txt")
tlok "mtl even / odd modes" "$1" 7 "$2" 1e-8
# (3) 均質な媒質・無損失 (εr = 2.25、v = c0/1.5)、遠端を G = L⁻¹/v の抵抗網で終端
awk 'BEGIN {
	v = 299792458 / 1.5; a = 3.5e-7; b = 7e-8; c = 4e-7; d = 2e-8; e = 9e-8; f = 3e-7;
	D = (a * ((c * f) - (e * e))) - (b * ((b * f) - (e * d))) + (d * ((b * e) - (c * d)));
	i11 = ((c * f) - (e * e)) / D; i21 = ((d * e) - (b * f)) / D; i22 = ((a * f) - (d * d)) / D;
	i31 = ((b * e) - (c * d)) / D; i32 = ((b * d) - (a * e)) / D; i33 = ((a * c) - (b * b)) / D;
	printf "OpenPEEC 1 0\ntitle = matched homogeneous line\nmtl = 0.5 0 0 1 4 2 5 3 6\n";
	printf "mtl_l = %.17g %.17g %.17g %.17g %.17g %.17g\n", a, b, c, d, e, f;
	printf "mtl_c = %.17g %.17g %.17g %.17g %.17g %.17g\n", i11 / (v * v), i21 / (v * v), i22 / (v * v), i31 / (v * v), i32 / (v * v), i33 / (v * v);
	printf "resistor = 4 5 %.17g\nresistor = 5 6 %.17g\n", -v / i21, -v / i32;
	printf "resistor = 4 6 %.17g\n", -v / i31;
	printf "resistor = 4 0 %.17g\nresistor = 5 0 %.17g\nresistor = 6 0 %.17g\n", v / (i11 + i21 + i31), v / (i21 + i22 + i32), v / (i31 + i32 + i33);
	printf "port = 1 0 50\nport = 2 0 50\nport = 3 0 50\nfrequency = 1e8 1e10 99\nend\n"
}' > "$WORK/mtl_hom.peec"
run mtl_hom.peec
# Z = v L のとき 50 (1 + S) = v L (1 - S) (逆行列を作らない形)
set -- $(mtlnum "$WORK/peec.s3p" | awk '
	BEGIN {split("3.5e-7 7e-8 2e-8 7e-8 4e-7 9e-8 2e-8 9e-8 3e-7", L, " ")}
	{v[NR - 1] = $1}
	END {
		for (k = 0; (19 * k) < NR; k++) for (i = 0; i < 3; i++) for (j = 0; j < 3; j++) for (c = 0; c < 2; c++) {
			d = 50 * (((i == j) && (c == 0)) + v[(19 * k) + 1 + (2 * ((3 * i) + j)) + c]);
			for (m = 0; m < 3; m++) d -= (299792458 / 1.5) * L[(3 * i) + m + 1] * (((m == j) && (c == 0)) - v[(19 * k) + 1 + (2 * ((3 * m) + j)) + c]);
			d /= 50; if (d < 0) d = -d; if (!(d <= mx)) mx = d
		}
		printf "%d %.3e\n", k, mx
	}')
tlok "mtl matched Z = v L" "$1" 100 "$2" 1e-8
# (4) 1 本の mtl = tline ... rlgc。給電線の遠端はどちらも浮いた節点
sed 's/^port = 1 2 50$/port = 10 0 50\ntline = 10 0 1 2 rlgc 0.2 5 2.5e-7 1e-4 1e-10 1e-3 0.01 1/' "$SRC/dipole_halfwave.peec" > "$WORK/mtl_dip_ref.peec"
run mtl_dip_ref.peec
cp "$csv" "$WORK/zin_mtl_ref.csv"
sed 's/^port = 1 2 50$/port = 10 0 50\nmtl = 0.2 0 2 10 1\nmtl_l = 2.5e-7\nmtl_c = 1e-10\nmtl_r = 5\nmtl_rs = 1e-3\nmtl_g = 1e-4\nmtl_tand = 0.01/' "$SRC/dipole_halfwave.peec" > "$WORK/mtl_dip.peec"
run mtl_dip.peec
cp "$csv" "$WORK/zin_mtl_dip.csv"
sed 's/^end$/compression = 1\nend/' "$WORK/mtl_dip.peec" > "$WORK/mtl_dip_c.peec"
run mtl_dip_c.peec
cp "$csv" "$WORK/zin_mtl_dip_c.csv"
# mtldiff <a.csv> <b.csv> : 点数と Zin の相対差の最大値
mtldiff() {
	paste -d, "$1" "$2" | awk -F, 'NR > 1 {
		e = sqrt((($3 - $10) ^ 2) + (($4 - $11) ^ 2)) / sqrt(($3 ^ 2) + ($4 ^ 2)); if (!(e <= mx)) mx = e; n++
	} END {printf "%d %.3e\n", n, mx}'
}
set -- $(mtldiff "$WORK/zin_mtl_ref.csv" "$WORK/zin_mtl_dip.csv")
tlok "mtl n=1 = tline (dipole)" "$1" 13 "$2" 1e-9
set -- $(mtldiff "$WORK/zin_mtl_dip.csv" "$WORK/zin_mtl_dip_c.csv")
tlok "mtl compress = dense" "$1" 13 "$2" 1e-12
# (5) 拒否 : 端子の数、長さ、信号導体 = 基準、行列の要素数、L / C の欠落、C の非対角の符号、
#     正定値でない L、負の R、mtl の無い mtl_l、負の tanδ、spice = 1 との併用
mtlbad=0
for ed in 's/^mtl = .*/mtl = 0.5 0 0 1 4 2 5 3/' 's/^mtl = 0.5/mtl = 0/' 's/^mtl = 0.5 0 0 1/mtl = 0.5 0 0 0/' \
          's/^mtl_l = 3.5e-7/mtl_l =/' '/^mtl_l/d' '/^mtl_c/d' 's/^\(mtl_c = 1.2e-10\) -/\1 /' 's/^mtl_l = 3.5e-7 7e-8/mtl_l = 3.5e-7 5e-7/' \
          's/^mtl_r = 5/mtl_r = -5/' '/^mtl = /d' 's/^mtl_tand = /mtl_tand = -/' 's/^title = .*/&\nspice = 1/'; do
	sed "$ed" "$SRC/mtl_line.peec" > "$WORK/mtl_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1) && mtlbad=1
	grep -q '\*\*\*.*mtl' "$WORK/mtl_bad.out" || mtlbad=1
done
if [ "$mtlbad" = 0 ]; then
	printf "%-24s -> OK (12/12 malformed inputs rejected)\n" "mtl parser guard"
else
	printf "%-24s -> NG\n" "mtl parser guard" >&2
	status=1
fi

# (ca) 断面の寸法から求める多導体の線路 (mtl_wire / mtl_ref)。mtl_wire.peec の先頭コメント (1) - (6)
# (1)(2) 導体 1 本 : 丸線 2 本 / 地板 / 偏心同軸の厳密解
: > "$WORK/mtl_exact.txt"
for tl in "wire 0.5e-3 0.3e-3 1.0e-3" "wire 0.5e-3 0.5e-3 1.03e-3" "plane 0.5e-3 0.55e-3 0" "plane 0.5e-3 3e-3 0" "shield 0.5e-3 2e-3 0" "shield 0.5e-3 2e-3 1.4e-3"; do
	set -- $tl
	case "$1" in
		wire) tlw="0.3e-3 0.4e-3 $2"; tlr="wire $(awk -v d="$4" 'BEGIN {printf "%.17g %.17g", 0.3e-3 + (0.6 * d), 0.4e-3 + (0.8 * d)}') $3" ;;
		plane) tlw="1e-3 $3 $2"; tlr="plane" ;;
		*) tlw="$(awk -v d="$4" 'BEGIN {printf "%.17g %.17g", 0.6 * d, -0.8 * d}') $2"; tlr="shield $3" ;;
	esac
	printf 'OpenPEEC 1 0\ntitle = one wire\nmtl = 1 0 0 1 2\nmtl_wire = %s\nmtl_ref = %s\nmtl_sigma = 5.8e7 3e7\nport = 1 0 50\nfrequency = 1e6 1e6 0\nend\n' "$tlw" "$tlr" > "$WORK/mtl_one.peec"
	run mtl_one.peec
	echo "$tl $(awk '$1 == "mtl_l" {l = $3} $1 == "mtl_rs" {r = $3} END {print l, r}' "$log")" >> "$WORK/mtl_exact.txt"
done
set -- $(awk '
	function lx(t, a, b, d,   u) {
		u = (t == "wire") ? (((d * d) - (a * a) - (b * b)) / (2 * a * b)) : (t == "plane") ? (b / a) : (((b * b) + (a * a) - (d * d)) / (2 * a * b));
		return 2e-7 * log(u + sqrt((u * u) - 1))
	}
	# 壁を x (信号導体) / y (基準導体) だけ後退させた L
	function lw(t, a, b, d, x, y) {return lx(t, a - x, (t == "wire") ? (b - y) : (b + y), d)}
	function dif(k,   h) {h = 1e-7; return (8 * (lw($1, $2, $3, $4, k * h, (1 - k) * h) - lw($1, $2, $3, $4, -k * h, (k - 1) * h)) - (lw($1, $2, $3, $4, 2 * k * h, 2 * (1 - k) * h) - lw($1, $2, $3, $4, -2 * k * h, 2 * (k - 1) * h))) / (12 * h)}
	{
		mu = 16e-7 * atan2(1, 1); PI = 4 * atan2(1, 1);
		e = ($5 / lx($1, $2, $3, $4)) - 1; if (e < 0) e = -e; if (!(e <= ml)) ml = e;
		r = ((sqrt(PI * mu / 5.8e7) * dif(1)) + (sqrt(PI * mu / 3e7) * dif(0))) / mu;
		e = ($6 / r) - 1; if (e < 0) e = -e; if (!(e <= mr)) mr = e; n++
	} END {printf "%d %.3e %.3e\n", n, ml, mr}' "$WORK/mtl_exact.txt")
tlok "mtl wire L (exact)" "$1" 6 "$2" 1e-9
tlok "mtl wire Rs (Wheeler)" "$1" 6 "$3" 1e-6
# (3)(4) 丸線 3 本 : 電荷重畳法。長さは mm で計算し、L は尺度に依らず、Rs は 1/長さ
mtlnn=0; mtlll=0; mtlrr=0; mtllc=0
for tl in "plane" "wire 1.6e-3 0.1e-3 0.5e-3" "shield 5e-3"; do
	sed "s/^mtl_ref = .*/mtl_ref = $tl/" "$SRC/mtl_wire.peec" > "$WORK/mtl_sec.peec"
	run mtl_sec.peec
	set -- $(awk -v ref="${tl%% *}" '
		function put(x, y, r,   k) {
			nc++; for (k = 0; k < K; k++) {
				np++; own[np] = nc; px[np] = x + (r * cos(2 * PI * k / K)); py[np] = y + (r * sin(2 * PI * k / K));
				sx[np] = x + (f * r * cos(2 * PI * k / K)); sy[np] = y + (f * r * sin(2 * PI * k / K))
			}
		}
		# 壁を信号導体で d1、基準導体で d2 だけ後退させた P (3 x 3) を PP[id, i, j] へ
		function csm(id, d1, d2,   i, j, k, n, m, t, c, nr) {
			np = nc = 0; f = 0.5; split("0 1.2 0.5 1.4 1.5 0.4 0.4 2.8 0.6", W, " ");
			for (c = 0; c < 3; c++) put(W[(3 * c) + 1], W[(3 * c) + 2] + ((ref == "plane") ? d2 : 0), W[(3 * c) + 3] - d1);
			if (ref == "wire") put(1.6, 0.1, 0.5 - d2);
			if (ref == "shield") {f = 1.6; put(0, 0, 5 + d2)}
			# 未知数 : 線電荷 np 個、円の電位 nc 個 (シールドは電位 0 に固定し、電荷は自由)
			n = np + nc; nr = 3;
			for (i = 1; i <= n; i++) for (j = 1; j <= n + nr; j++) A[i,j] = 0;
			for (i = 1; i <= np; i++) {
				for (j = 1; j <= np; j++) {
					A[i,j] = -0.5 * log(((px[i] - sx[j]) ^ 2) + ((py[i] - sy[j]) ^ 2));
					if (ref == "plane") A[i,j] += 0.5 * log(((px[i] - sx[j]) ^ 2) + ((py[i] + sy[j]) ^ 2))
				}
				A[i,np + own[i]] = -1
			}
			for (c = 1; c <= nc; c++) {
				if ((ref == "shield") && (c == 4)) {A[np + c, np + c] = 1; continue}
				for (j = 1; j <= np; j++) if (own[j] == c) A[np + c, j] = 1;
				for (k = 1; k <= 3; k++) A[np + c, n + k] = (c == k) ? 1 : (c == 4) ? -1 : 0
			}
			for (k = 1; k <= n; k++) {
				m = k; for (i = k + 1; i <= n; i++) if ((A[i,k] ^ 2) > (A[m,k] ^ 2)) m = i;
				if (m != k) for (j = k; j <= n + nr; j++) {t = A[k,j]; A[k,j] = A[m,j]; A[m,j] = t}
				for (i = k + 1; i <= n; i++) if (A[i,k] != 0) {t = A[i,k] / A[k,k]; for (j = k + 1; j <= n + nr; j++) A[i,j] -= t * A[k,j]}
			}
			# 電位の未知数は最後の nc 個なので、後退代入はそこまででよい
			for (k = 1; k <= 3; k++) {
				for (i = n; i > np; i--) {t = A[i,n + k]; for (j = i + 1; j <= n; j++) t -= A[i,j] * X[j]; X[i] = t / A[i,i]}
				for (i = 1; i <= 3; i++) PP[id,i,k] = X[np + i] - ((ref == "wire") ? X[np + 4] : 0)
			}
		}
		BEGIN {PI = 4 * atan2(1, 1); K = 32}
		$1 ~ /^mtl_(l|c|r|rs)$/ {k = 2; for (i = 1; i <= 3; i++) for (j = 1; j <= i; j++) {k++; M[$1,i,j] = M[$1,j,i] = $k}}
		END {
			mu = 4e-7 * PI; h = 2e-3; csm(0, 0, 0); csm(1, h, 0); csm(2, -h, 0); csm(3, 0, h); csm(4, 0, -h);
			for (i = 1; i <= 3; i++) for (j = 1; j <= 3; j++) {
				e = (M["mtl_l",i,j] / (2e-7 * PP[0,i,j])) - 1; if (e < 0) e = -e; if (!(e <= ml)) ml = e;
				w = ((sqrt(PI * mu / 5.8e7) * (PP[1,i,j] - PP[2,i,j])) + (sqrt(PI * mu / 3e7) * (PP[3,i,j] - PP[4,i,j]))) / (2 * h) * 1000 / (2 * PI);
				e = (M["mtl_rs",i,j] / w) - 1; if (e < 0) e = -e; if (!(e <= mr)) mr = e;
				t = 0; for (k = 1; k <= 3; k++) t += M["mtl_l",i,k] * M["mtl_c",k,j];
				e = (t * (299792458 ^ 2) / 2.25) - (i == j); if (e < 0) e = -e; if (!(e <= mc)) mc = e; n++
			}
			printf "%d %.3e %.3e %.3e\n", n, ml, mr, mc
		}' "$log")
	mtlnn=$((mtlnn + $1))
	mtlll=$(awk -v a="$mtlll" -v b="$2" 'BEGIN {print (b + 0 <= a + 0) ? a : b}')
	mtlrr=$(awk -v a="$mtlrr" -v b="$3" 'BEGIN {print (b + 0 <= a + 0) ? a : b}')
	mtllc=$(awk -v a="$mtllc" -v b="$4" 'BEGIN {print (b + 0 <= a + 0) ? a : b}')
done
tlok "mtl 3 wires L (CSM)" "$mtlnn" 27 "$mtlll" 1e-6
tlok "mtl 3 wires Rs (CSM)" "$mtlnn" 27 "$mtlrr" 1e-4
tlok "mtl 3 wires L C" "$mtlnn" 27 "$mtllc" 1e-8
# (5) ログの行列を貼り付けた入力 = 断面の寸法の入力
cp "$SRC/mtl_wire.peec" "$WORK/"
run mtl_wire.peec
mtlnum "$WORK/peec.s6p" > "$WORK/mtl_sec.txt"
sed -n 's/^  \(mtl_[a-z]* = .*\)/\1/p' "$log" > "$WORK/mtl_mat.txt"
awk -v fm="$WORK/mtl_mat.txt" '/^mtl_(wire|ref|er|sigma) / {next} {print} /^mtl = / {while ((getline t < fm) > 0) print t}' "$SRC/mtl_wire.peec" > "$WORK/mtl_paste.peec"
run mtl_paste.peec
mtlnum "$WORK/peec.s6p" > "$WORK/mtl_paste.txt"
set -- $(paste "$WORK/mtl_sec.txt" "$WORK/mtl_paste.txt" | awk '((NR - 1) % 73) != 0 {d = $1 - $2; if (d < 0) d = -d; if (!(d <= mx)) mx = d; n++} END {printf "%d %.3e\n", n, mx}')
tlok "mtl section = matrices" "$1" 504 "$2" 1e-7
# (6) 拒否 : 数、重なり、地板との接触、半径 0、シールドの外、基準の欠落 / 書き間違い、
#     mtl_l / mtl_rs との併用、mtl_wire の無い mtl_er、εr < 1、σ <= 0、近すぎて収束しない線
mtlbad=0
for ed in 's/^\(mtl_wire = .*\) 0.6e-3$/\1/' 's/ 1.4e-3 1.5e-3 0.4e-3/ 0.8e-3 1.2e-3 0.4e-3/' 's/^mtl_wire = 0 1.2e-3/mtl_wire = 0 0.5e-3/' \
          's/ 0.6e-3$/ 0/' 's/^mtl_ref = .*/mtl_ref = shield 3e-3/' '/^mtl_ref/d' 's/^mtl_ref = .*/mtl_ref = wire 0 0/' \
          's/^mtl_ref = .*/&\nmtl_l = 1e-6 0 1e-6 0 0 1e-6/' 's/^mtl_ref = .*/&\nmtl_rs = 1e-3 0 1e-3 0 0 1e-3/' '/^mtl_wire/d; /^mtl_ref/d' \
          's/^mtl_er = .*/mtl_er = 0.5/' 's/^mtl_sigma = .*/mtl_sigma = 0/' 's/ 1.4e-3 1.5e-3 0.4e-3/ 0.9001e-3 1.2e-3 0.4e-3/'; do
	sed "$ed" "$SRC/mtl_wire.peec" > "$WORK/mtl_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1) && mtlbad=1
	grep -q '\*\*\*.*mtl' "$WORK/mtl_bad.out" || mtlbad=1
done
if [ "$mtlbad" = 0 ]; then
	printf "%-24s -> OK (13/13 malformed inputs rejected)\n" "mtl section guard"
else
	printf "%-24s -> NG\n" "mtl section guard" >&2
	status=1
fi

# (cb) 絶縁被覆 (mtl_coat)。mtl_coat.peec の先頭コメント (1) - (5)
# mtlone <mtl_wire> <mtl_ref> <mtl_coat か空> <εr> <mtl_tand> : 1 点だけ解いて peec.log を作る
mtlone() {
	awk -v w="$1" -v r="$2" -v c="$3" -v e="$4" -v t="$5" 'BEGIN {
		n = split(w, a, " ") / 3; printf "OpenPEEC 1 0\ntitle = section\nmtl = 1 0 0"; for (i = 1; i <= n; i++) printf " %d %d", i, n + i;
		printf "\nmtl_wire = %s\nmtl_ref = %s\nmtl_er = %s\nmtl_tand = %s\n", w, r, e, t; if (c != "") print "mtl_coat = " c;
		printf "port = 1 0 50\nfrequency = 1e6 1e6 0\nend\n"
	}' > "$WORK/mtl_one.peec"
	run mtl_one.peec
}
# (1) 同心の被覆 + シールド
mtlone "0 0 0.5e-3" "shield 2e-3" "0.9e-3 3.5" 1.5 "0.001 0.02"
set -- $(awk '$1 == "mtl_c" {c = $3} $1 == "C*tand" {g = $3} END {
	k = 2 * 4 * atan2(1, 1) / (299792458 ^ 2 * 16e-7 * atan2(1, 1)); u = log(0.9 / 0.5) / 3.5; v = log(2 / 0.9) / 1.5;
	x = k / (u + v); y = x * x * ((0.02 * u) + (0.001 * v)) / k;
	e = (c / x) - 1; if (e < 0) e = -e; mx = e; e = (g / y) - 1; if (e < 0) e = -e; if (!(e <= mx)) mx = e; printf "2 %.3e\n", mx
}' "$log")
tlok "mtl coat coax C and G" "$1" 2 "$2" 1e-9
# (2) 極限
mtlw="0 3e-3 1e-3 2.5e-3 2e-3 0.6e-3 -1e-3 6e-3 1.5e-3"
mtlb="0 3e-3 1.2e-3 2.5e-3 2e-3 0.9e-3 -1e-3 6e-3 1.6e-3"
: > "$WORK/mtl_lim.txt"
for tl in "plane" "wire 2e-3 -3e-3 1e-3" "shield 9e-3"; do
	tlb="$tl"; mtle1=""; mtle2=""
	case "$tl" in wire*) tlb="wire 2e-3 -3e-3 1.3e-3"; mtle1=" 1.3e-3 2"; mtle2=" 1.3e-3 1e13" ;; esac
	mtlone "$mtlw" "$tl" "" 2 0; awk '$1 == "mtl_c"' "$log" >> "$WORK/mtl_lim.txt"
	mtlone "$mtlw" "$tl" "1.2e-3 2 0.9e-3 2 1.6e-3 2$mtle1" 2 0; awk '$1 == "mtl_c"' "$log" >> "$WORK/mtl_lim.txt"
	mtlone "$mtlb" "$tlb" "" 2 0; awk '$1 == "mtl_c"' "$log" >> "$WORK/mtl_lim.txt"
	mtlone "$mtlw" "$tl" "1.2e-3 1e13 0.9e-3 1e13 1.6e-3 1e13$mtle2" 2 0; awk '$1 == "mtl_c"' "$log" >> "$WORK/mtl_lim.txt"
done
set -- $(awk '(NR % 2) == 1 {for (i = 3; i <= NF; i++) a[i] = $i; next} {for (i = 3; i <= NF; i++) {e = ($i / a[i]) - 1; if (e < 0) e = -e; if (!(e <= mx)) mx = e; n++}} END {printf "%d %.3e\n", n, mx}' "$WORK/mtl_lim.txt")
tlok "mtl coat limits" "$1" 36 "$2" 1e-9
# (3) 電荷重畳法
mtlnn=0; mtlll=0; mtlgg=0
for nl in 1 2; do
	if [ $nl = 1 ]; then cp "$SRC/mtl_coat.peec" "$WORK/mtl_ct.peec"
	else sed -e 's/^mtl_coat = .*/&\nmtl_coat = 1e-3 2 0.9e-3 5/' -e 's/^mtl_tand = .*/mtl_tand = 0 0.02 0.005/' "$SRC/mtl_coat.peec" > "$WORK/mtl_ct.peec"; fi
	run mtl_ct.peec
	set -- $(awk -v NL=$nl '
	# 点 (x, y)、法線 (nx, ny) に置いた線電荷 (sx, sy) の電位 -ln r と法線微分
	function src(x, y, nx, ny, sx, sy,   d) {d = ((x - sx) ^ 2) + ((y - sy) ^ 2); P = -0.5 * log(d); D = -(((x - sx) * nx) + ((y - sy) * ny)) / d}
	# C (2 x 2) を CC[id, i, j] へ (2π ε0 を単位とする)。層 l の比誘電率を q 番の層だけ s 倍する。
	# 線 w の電荷の組 (K 個ずつ) : 層 l の内側 2l と外側 2l + 1、最後 (2 NL) が外の空間 (地板の鏡像つき)
	function csm(id, q, s,   i, j, k, m, n, w, v, t, x, y, c0, s0, p, r, l, M, o, g, h) {
		M = (2 * NL) + 1; n = 2 * M * K;
		for (i = 1; i <= n; i++) for (j = 1; j <= n + 2; j++) A[i,j] = 0;
		for (w = 0; w < 2; w++) for (k = 0; k < K; k++) {
			c0 = cos(2 * PI * k / K); s0 = sin(2 * PI * k / K); o = M * K * w; i = o + k + 1;
			for (l = 0; l < NL; l++) {
				g = E[l,w] * ((l == q) ? s : 1);
				for (h = 0; h < 2; h++) {
					# h = 0 : 層の内側の面 (l = 0 は導体の表面、電位 = V)、h = 1 : 外側の面。電位と電束の連続
					x = X[w] + (B[l + h,w] * c0); y = Y[w] + (B[l + h,w] * s0); m = i + (((2 * (l + h)) - 1) * K);
					if (l + h == 0) {A[i,n + 1 + w] = 1; m = i}
					for (j = 0; j < K; j++) {
						src(x, y, c0, s0, X[w] + (0.55 * B[l,w] * C[j]), Y[w] + (0.55 * B[l,w] * T[j])); p = P; r = D;
						src(x, y, c0, s0, X[w] + (1.8 * B[l + 1,w] * C[j]), Y[w] + (1.8 * B[l + 1,w] * T[j]));
						t = h ? 1 : ((l > 0) ? -1 : 1); v = o + (2 * l * K) + j + 1;
						A[m,v] += t * p; A[m,v + K] += t * P;
						if (l + h > 0) {A[m + K,v] += t * g * r; A[m + K,v + K] += t * g * D}
					}
				}
			}
			m = i + (((2 * NL) - 1) * K);
			for (v = 0; v < 2; v++) for (j = 0; j < K; j++) {
				src(x, y, c0, s0, X[v] + (0.55 * B[NL,v] * C[j]), Y[v] + (0.55 * B[NL,v] * T[j])); p = P; r = D;
				src(x, y, c0, s0, X[v] + (0.55 * B[NL,v] * C[j]), -Y[v] - (0.55 * B[NL,v] * T[j]));
				t = (M * K * v) + (2 * NL * K) + j + 1; A[m,t] = P - p; A[m + K,t] = D - r
			}
		}
		for (k = 1; k <= n; k++) {
			m = k; for (i = k + 1; i <= n; i++) if ((A[i,k] ^ 2) > (A[m,k] ^ 2)) m = i;
			if (m != k) for (j = k; j <= n + 2; j++) {t = A[k,j]; A[k,j] = A[m,j]; A[m,j] = t}
			for (i = k + 1; i <= n; i++) if (A[i,k] != 0) {t = A[i,k] / A[k,k]; for (j = k + 1; j <= n + 2; j++) A[i,j] -= t * A[k,j]}
		}
		for (v = 0; v < 2; v++) {
			for (i = n; i >= 1; i--) {t = A[i,n + 1 + v]; for (j = i + 1; j <= n; j++) t -= A[i,j] * Z[j]; Z[i] = t / A[i,i]}
			for (w = 0; w < 2; w++) {t = 0; for (j = 1; j <= K; j++) t += Z[(((2 * NL) + 1) * K * w) + j]; CC[id,w,v] = E[0,w] * ((q == 0) ? s : 1) * t}
		}
	}
	$1 == "mtl_c" {c[0] = $3; c[1] = $4; c[2] = $4; c[3] = $5}
	$1 == "C*tand" {g[0] = $3; g[1] = $4; g[2] = $4; g[3] = $5}
	END {
		PI = 4 * atan2(1, 1); K = 32; for (j = 0; j < K; j++) {C[j] = cos(2 * PI * j / K); T[j] = sin(2 * PI * j / K)}
		X[0] = 0; Y[0] = 1.5; X[1] = 2.2; Y[1] = 1.8; B[0,0] = 0.5; B[1,0] = 0.8; B[2,0] = 1; B[0,1] = 0.4; B[1,1] = 0.7; B[2,1] = 0.9;
		E[0,0] = 3.5; E[0,1] = 2.3; E[1,0] = 2; E[1,1] = 5; td[0] = 0.02; td[1] = 0.005;
		h = 2e-3; csm(0, 0, 1); for (l = 0; l < NL; l++) {csm(1 + (2 * l), l, 1 + h); csm(2 + (2 * l), l, 1 - h)}
		u = 2 * PI / (299792458 ^ 2 * 4e-7 * PI);
		for (i = 0; i < 4; i++) {
			w = int(i / 2); v = i % 2;
			e = (c[i] / (u * CC[0,w,v])) - 1; if (e < 0) e = -e; if (!(e <= mc)) mc = e;
			t = 0; for (l = 0; l < NL; l++) t += td[l] * u * (CC[1 + (2 * l),w,v] - CC[2 + (2 * l),w,v]) / (2 * h);
			e = (g[i] / t) - 1; if (e < 0) e = -e; if (!(e <= mg)) mg = e
		}
		printf "%d %.3e %.3e\n", i, mc, mg
	}' "$log")
	mtlnn=$((mtlnn + $1))
	mtlll=$(awk -v a="$mtlll" -v b="$2" 'BEGIN {print (b + 0 <= a + 0) ? a : b}')
	mtlgg=$(awk -v a="$mtlgg" -v b="$3" 'BEGIN {print (b + 0 <= a + 0) ? a : b}')
done
tlok "mtl coat C (CSM)" "$mtlnn" 8 "$mtlll" 1e-6
tlok "mtl coat G (CSM)" "$mtlnn" 8 "$mtlgg" 1e-4
# (4) 被覆線 1 本 = tline ... rlgc
printf 'OpenPEEC 1 0\ntitle = one insulated wire\nmtl = 0.5 0 0 1 2\nmtl_wire = 0 1.5e-3 0.5e-3\nmtl_coat = 0.8e-3 3.5\nmtl_ref = plane\nmtl_tand = 0 0.02\nresistor = 2 0 100\nport = 1 0 50\nfrequency = 1e6 1e10 12 log\nend\n' > "$WORK/mtl_coat1.peec"
run mtl_coat1.peec
cp "$csv" "$WORK/zin_mtl_coat.csv"
tlhf=$(awk '$1 == "mtl_l" {l = $3} $1 == "mtl_c" {c = $3} $1 == "C*tand" {g = $3} END {printf "tline = 1 0 2 0 rlgc 0.5 0 %s 0 %s 0 %.12g", l, c, g / c}' "$log")
sed -e "s/^mtl = .*/$tlhf/" -e '/^mtl_/d' "$WORK/mtl_coat1.peec" > "$WORK/mtl_coat2.peec"
run mtl_coat2.peec
set -- $(mtldiff "$WORK/zin_mtl_coat.csv" "$csv")
tlok "mtl coat = tline tanD" "$1" 13 "$2" 1e-6
# (5) 拒否 : 組の数、外半径 < 導体、εr < 1、被覆の重なり、地板を越える被覆、mtl_wire の無い mtl_coat、
#     負の tanδ、被覆の無い 2 個目の tanδ。接した被覆 (リボンケーブル、基準も被覆線) は受け付ける
mtlbad=0
for ed in 's/^mtl_coat = .*/mtl_coat = 0.8e-3 3.5/' 's/^mtl_coat = 0.8e-3/mtl_coat = 0.4e-3/' 's/^\(mtl_coat = 0.8e-3\) 3.5/\1 0.9/' \
          's/^mtl_coat = 0.8e-3/mtl_coat = 1.45e-3/; s/ 2.2e-3 1.8e-3 0.4e-3/ 2e-3 1.8e-3 0.4e-3/' 's/^mtl_coat = 0.8e-3/mtl_coat = 1.51e-3/' \
          '/^mtl_wire/d; /^mtl_ref/d; /^mtl_sigma/d' 's/^mtl_tand = .*/mtl_tand = 0 -0.02/' '/^mtl_coat/d' \
          's/^mtl_coat = .*/&\nmtl_coat = 0.7e-3 2 0.9e-3 5/' 's/^mtl_coat = .*/&\nmtl_coat = 1e-3 2/' 's/^mtl_tand = .*/mtl_tand = 0 0.02 0.01/'; do
	sed "$ed" "$SRC/mtl_coat.peec" > "$WORK/mtl_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1) && mtlbad=1
	grep -q '\*\*\*.*mtl' "$WORK/mtl_bad.out" || mtlbad=1
done
mtlone "1.27e-3 0 0.3e-3 2.54e-3 0 0.3e-3 3.81e-3 0 0.3e-3" "wire 0 0 0.3e-3" "0.635e-3 3.5 0.635e-3 3.5 0.635e-3 3.5 0.635e-3 3.5" 1 "0 0.02"
grep -q '^  C\*tand = ' "$log" || mtlbad=1
if [ "$mtlbad" = 0 ]; then
	printf "%-24s -> OK (11/11 malformed inputs rejected, touching coats accepted)\n" "mtl coat guard"
else
	printf "%-24s -> NG\n" "mtl coat guard" >&2
	status=1
fi

# (cc) 周波数依存の厳密な直列インピーダンス (mtl_skin = 1)。mtl_skin.peec の先頭コメント (1) - (5)
# mtlzs <Touchstone> : 2 導体の Zs [ohm/m] を「周波数 r11 x11 r12 x12 r22 x22」で (z0 = 10 mΩ、長さ 1 cm、遠端 1 uΩ)
mtlzs() {
	mtlnum "$1" | awk '
		function mul(a, b, c, d) {MR = (a * c) - (b * d); MI = (a * d) + (b * c)}
		{v[(NR - 1) % 9] = $1}
		(NR % 9) == 0 {
			# Z = z0 (1 - S)^-1 (1 + S) = z0 (2 (1 - S)^-1 - 1)
			ar = 1 - v[1]; ai = -v[2]; br = -v[3]; bi = -v[4]; cr = -v[5]; ci = -v[6]; dr = 1 - v[7]; di = -v[8];
			mul(ar, ai, dr, di); er = MR; ei = MI; mul(br, bi, cr, ci); er -= MR; ei -= MI; m = (er * er) + (ei * ei); er /= m; ei = -ei / m;
			mul(dr, di, er, ei); z11r = (0.01 * ((2 * MR) - 1)) - 1e-6; z11i = 0.02 * MI;
			mul(-br, -bi, er, ei); z12r = 0.02 * MR; z12i = 0.02 * MI;
			mul(ar, ai, er, ei); z22r = (0.01 * ((2 * MR) - 1)) - 1e-6; z22i = 0.02 * MI;
			printf "%.10g %.12e %.12e %.12e %.12e %.12e %.12e\n", v[0], 100 * z11r, 100 * z11i, 100 * z12r, 100 * z12i, 100 * z22r, 100 * z22i
		}'
}
mtlnn=0; mtlll=0
for tl in "shield 2.5e-3 0.2e-3" "wire 0.3e-3 1.7e-3 0.6e-3" "plane"; do
	mtly=0; [ "$tl" = plane ] && mtly=0.8e-3      # 地板のときは線を持ち上げる
	awk -v y="$mtly" '$1 == "mtl_wire" {$4 += y; $7 += y} {print}' "$SRC/mtl_skin.peec" | sed "s/^mtl_ref = .*/mtl_ref = $tl/" > "$WORK/mtl_sk.peec"
	run mtl_sk.peec
	set -- $(mtlzs "$WORK/peec.s2p" | awk -v ref="$tl" -v y0="$mtly" '
		# 高調波 k の表面での ρA'"'"'/A を QR + j QI へ
		function der(r) {gr = -(ur / r) + (k2 / (r * r) * Ar) - (s2 * Ai); gi = -(ui / r) + (k2 / (r * r) * Ai) + (s2 * Ar)}
		function surf(k, r, t, sg,   n, i, h, x, a0, b0, c0, d0, p, m, cr, ci, z, a, b, c, d) {
			s2 = W * MU * sg; k2 = k * k; n = 400;
			if (t == 0) {
				# 中心から 0.1 r までは級数 A = ρ^k Σ (jz)^m k!/(m! (m+k)!)
				x = 0.1 * r; z = s2 * x * x / 4; cr = 1; ci = 0; Ar = 1; Ai = 0; ur = k; ui = 0;
				for (m = 1; m <= 12; m++) {p = -ci * z / (m * (m + k)); ci = cr * z / (m * (m + k)); cr = p; Ar += cr; Ai += ci; ur += (k + (2 * m)) * cr; ui += (k + (2 * m)) * ci}
				ur /= x; ui /= x; h = (r - x) / n
			} else {x = r + t; Ar = 1; Ai = 0; ur = -k / x; ui = 0; h = -t / n}
			for (i = 0; i < n; i++) {
				a0 = Ar; b0 = Ai; c0 = ur; d0 = ui; der(x);
				a = ur; b = ui; c = gr; d = gi;
				Ar = a0 + (h * ur / 2); Ai = b0 + (h * ui / 2); ur = c0 + (h * gr / 2); ui = d0 + (h * gi / 2); der(x + (h / 2));
				a += 2 * ur; b += 2 * ui; c += 2 * gr; d += 2 * gi;
				Ar = a0 + (h * ur / 2); Ai = b0 + (h * ui / 2); ur = c0 + (h * gr / 2); ui = d0 + (h * gi / 2); der(x + (h / 2));
				a += 2 * ur; b += 2 * ui; c += 2 * gr; d += 2 * gi;
				Ar = a0 + (h * ur); Ai = b0 + (h * ui); ur = c0 + (h * gr); ui = d0 + (h * gi); der(x + h);
				Ar = a0 + (h * (a + ur) / 6); Ai = b0 + (h * (b + ui) / 6); ur = c0 + (h * (c + gr) / 6); ui = d0 + (h * (d + gi) / 6); x += h
			}
			p = (Ar * Ar) + (Ai * Ai); QR = r * ((ur * Ar) + (ui * Ai)) / p; QI = r * ((ui * Ar) - (ur * Ai)) / p
		}
		# 地板 (半無限の導体) の項 ln d + 2 ∫ e^(-v h) cos(v x)/(v + s) dv (Carson、v = e^u の台形則) : LR + j LI と x、h での微分
		function earth(x, h,   u, v, q, sr, si, d, tr, ti, e, c, z) {
			d = (x * x) + (h * h); LR = 0.5 * log(d); XR = x / d; HR = h / d; LI = XI = HI = 0;
			for (u = -20; u < 5; u += 0.15) {
				v = exp(u) / h; q = sqrt((v ^ 4) + ((W * MU * GP) ^ 2)); sr = sqrt((q + (v * v)) / 2); si = W * MU * GP / (2 * sr);
				d = ((v + sr) ^ 2) + (si * si); e = 0.3 * v * exp(-v * h); tr = e * (v + sr) / d; ti = -e * si / d; c = cos(v * x); z = sin(v * x);
				LR += tr * c; LI += ti * c; XR -= tr * v * z; XI -= ti * v * z; HR -= tr * v * c; HI -= ti * v * c
			}
		}
		BEGIN {
			PI = 4 * atan2(1, 1); MU = 4e-7 * PI; K = 20; NC = 3; GP = 3e7; split(ref, w, " "); sh = (w[1] == "shield"); pl = (w[1] == "plane");
			X[0] = 0.9e-3; Y[0] = 0; R[0] = 0.5e-3; G[0] = 5.8e7; X[1] = -0.7e-3; Y[1] = 0.6e-3; R[1] = 0.4e-3; G[1] = 5.8e7; G[2] = 3e7; T[0] = T[1] = 0;      # 未代入の要素を関数に渡すと gawk 5.2 が壊れる
			Y[0] += y0; Y[1] += y0; X[2] = Y[2] = 0; if (pl) NC = 2; zr[2] = zi[2] = 0;
			if (sh) {X[2] = Y[2] = 0; R[2] = w[2]; T[2] = w[3]} else {X[2] = w[2]; Y[2] = w[3]; R[2] = w[4]; T[2] = 0}
			N = NC * K;
			for (c = 0; c < NC; c++) for (j = 0; j < K; j++) {f = (T[c] > 0) ? 1.8 : 0.5; sx[(c * K) + j] = X[c] + (f * R[c] * cos(2 * PI * j / K)); sy[(c * K) + j] = Y[c] + (f * R[c] * sin(2 * PI * j / K))}
			# 円 c、高調波 h (0, 1c, 1s, 2c, ...) への電荷 j の寄与 : A と ρ dA/dρ
			for (c = 0; c < NC; c++) for (i = 0; i < K; i++) {
				x = X[c] + (R[c] * cos(2 * PI * i / K)); y = Y[c] + (R[c] * sin(2 * PI * i / K));
				for (j = 0; j < N; j++) {
					dx = x - sx[j]; dy = y - sy[j]; d = (dx * dx) + (dy * dy); u = -0.5 * log(d); v = -((dx * (x - X[c])) + (dy * (y - Y[c]))) / d;
					for (h = 0; h < K; h++) {
						k = int((h + 1) / 2); p = ((h % 2) || (h == 0)) ? cos(2 * PI * i * k / K) : sin(2 * PI * i * k / K);
						U[(c * K) + h,j] += u * p / K; V[(c * K) + h,j] += v * p / K
					}
				}
			}
		}
		{
			W = 2 * PI * $1;
			if (pl) {
				split("", GU); split("", HU); split("", GV); split("", HV);
				for (c = 0; c < NC; c++) for (i = 0; i < K; i++) for (j = 0; j < N; j++) {
					t = cos(2 * PI * i / K); s = sin(2 * PI * i / K); earth(X[c] + (R[c] * t) - sx[j], Y[c] + (R[c] * s) + sy[j]);
					u = R[c] * ((XR * t) + (HR * s)); v = R[c] * ((XI * t) + (HI * s));
					for (h = 0; h < K; h++) {
						k = int((h + 1) / 2); p = (((h % 2) || (h == 0)) ? cos(2 * PI * i * k / K) : sin(2 * PI * i * k / K)) / K; m = (c * K) + h;
						GU[m,j] += LR * p; HU[m,j] += LI * p; GV[m,j] += u * p; HV[m,j] += v * p
					}
				}
			}
			for (c = 0; c < NC; c++) {
				surf(0, R[c], T[c], G[c]); m = W * MU / (2 * PI) / ((QR * QR) + (QI * QI)); zr[c] = m * QI; zi[c] = m * QR;
				if (T[c] > 0) {zr[c] = -zr[c]; zi[c] = -zi[c]}
				for (h = 0; h < K; h++) {
					i = (c * K) + h; k = int((h + 1) / 2);
					if (h % 2) surf(k, R[c], T[c], G[c]);
					for (j = 0; j < N; j++) {
						ur = U[i,j]; ui = 0; a[i,j] = V[i,j]; b[i,j] = 0;
						if (pl) {ur += GU[i,j]; ui = HU[i,j]; a[i,j] += GV[i,j]; b[i,j] = HV[i,j]}
						if (h > 0) {a[i,j] -= (QR * ur) - (QI * ui); b[i,j] -= (QI * ur) + (QR * ui)}
						else if (T[c] > 0) a[i,j] = (j >= c * K) ? 1 : 0          # シールドの電荷の和 = 0 (定数の自由度)
					}
					for (e = 0; e < 2; e++) {a[i,N + e] = (h > 0) ? 0 : (c == e) ? -1 : ((c == 2) && !sh) ? 1 : 0; b[i,N + e] = 0}
				}
			}
			for (k = 0; k < N; k++) {
				m = k; for (i = k + 1; i < N; i++) if (((a[i,k] ^ 2) + (b[i,k] ^ 2)) > ((a[m,k] ^ 2) + (b[m,k] ^ 2))) m = i;
				if (m != k) for (j = k; j < N + 2; j++) {t = a[k,j]; a[k,j] = a[m,j]; a[m,j] = t; t = b[k,j]; b[k,j] = b[m,j]; b[m,j] = t}
				d = (a[k,k] ^ 2) + (b[k,k] ^ 2);
				for (i = k + 1; i < N; i++) {
					p = ((a[i,k] * a[k,k]) + (b[i,k] * b[k,k])) / d; q = ((b[i,k] * a[k,k]) - (a[i,k] * b[k,k])) / d;
					for (j = k + 1; j < N + 2; j++) {a[i,j] -= (p * a[k,j]) - (q * b[k,j]); b[i,j] -= (p * b[k,j]) + (q * a[k,j])}
				}
			}
			for (e = 0; e < 2; e++) {
				for (i = N - 1; i >= 0; i--) {
					p = a[i,N + e]; q = b[i,N + e]; for (j = i + 1; j < N; j++) {p -= (a[i,j] * xr[j]) - (b[i,j] * xi[j]); q -= (a[i,j] * xi[j]) + (b[i,j] * xr[j])}
					d = (a[i,i] ^ 2) + (b[i,i] ^ 2); xr[i] = ((p * a[i,i]) + (q * b[i,i])) / d; xi[i] = ((q * a[i,i]) - (p * b[i,i])) / d
				}
				pr[2] = pi[2] = 0;
				for (c = 0; c < NC; c++) {
					pr[c] = pi[c] = 0;
					for (j = 0; j < N; j++) {ur = U[c * K,j]; ui = 0; if (pl) {ur += GU[c * K,j]; ui = HU[c * K,j]} pr[c] += (ur * xr[j]) - (ui * xi[j]); pi[c] += (ur * xi[j]) + (ui * xr[j])}
				}
				for (c = e; c < 2; c++) {
					l = W * MU / (2 * PI); er = zr[2] - (l * (pi[c] - pi[2])); ei = zi[2] + (l * (pr[c] - pr[2])); if (c == e) {er += zr[c]; ei += zi[c]}
					i = 2 + (2 * (c + e)); d = sqrt((($i - er) ^ 2) + (($(i + 1) - ei) ^ 2)) / sqrt((er * er) + (ei * ei)); if (!(d <= mx)) mx = d; n++
				}
			}
		}
		END {printf "%d %.3e\n", n, mx}')
	mtlnn=$((mtlnn + $1))
	mtlll=$(awk -v a="$mtlll" -v b="$2" 'BEGIN {print (b + 0 <= a + 0) ? a : b}')
done
tlok "mtl skin Zs (ODE)" "$mtlnn" 18 "$mtlll" 1e-5
# (2) 同心の 1 本 = tline ... coax
run tline_coax.peec
cp "$csv" "$WORK/zin_mtl_coax.csv"
sed 's/^tline = .*/mtl = 10 0 0 1 2\nmtl_wire = 0 0 0.45e-3\nmtl_ref = shield 1.47e-3 0.13e-3\nmtl_er = 2.25\nmtl_tand = 4e-4\nmtl_sigma = 5.8e7 3e7\nmtl_skin = 1/' "$SRC/tline_coax.peec" > "$WORK/mtl_coax.peec"
run mtl_coax.peec
set -- $(mtldiff "$WORK/zin_mtl_coax.csv" "$csv")
tlok "mtl skin = tline coax" "$1" 6 "$2" 1e-8
# (3) 直流の極限 (10 Hz) とシールドの直流抵抗
printf 'OpenPEEC 1 0\ntitle = dc limit\nmtl = 1 0 0 1 2\nmtl_wire = 0 0 0.5e-3\nmtl_ref = wire 1.3e-3 0.4e-3 0.4e-3\nmtl_sigma = 5.8e7 3e7\nmtl_skin = 1\nresistor = 2 0 1e-6\nport = 1 0 50\nfrequency = 10 10 0\nend\n' > "$WORK/mtl_dc.peec"
run mtl_dc.peec
cp "$csv" "$WORK/zin_mtl_dc.csv"
sed '/^mtl_skin/d' "$SRC/mtl_skin.peec" > "$WORK/mtl_sk0.peec"
run mtl_sk0.peec
set -- $(awk -v fz="$WORK/zin_mtl_dc.csv" '$1 == "mtl_r" {r = $4} END {
	PI = 4 * atan2(1, 1); getline t < fz; getline t < fz; split(t, z, ",");
	e = ((z[3] - 1e-6) * PI / ((1 / (5.8e7 * 0.25e-6)) + (1 / (3e7 * 0.16e-6)))) - 1; if (e < 0) e = -e; mx = e;
	e = (z[4] / (20 * PI) / (2e-7 * (log(1.85 / 0.2) + 0.5))) - 1; if (e < 0) e = -e; if (!(e <= mx)) mx = e;
	e = (r * 3e7 * PI * ((2.7e-3 ^ 2) - (2.5e-3 ^ 2))) - 1; if (e < 0) e = -e; if (!(e <= mx)) mx = e; printf "3 %.3e\n", mx
}' "$log")
tlok "mtl skin dc limit" "$1" 3 "$2" 1e-5
# (4) 高周波の極限 : 差が 1/√f で減る
for x in 0 1; do
	sed -e 's/^mtl_ref = .*/mtl_ref = plane/' -e 's/^mtl_wire = .*/mtl_wire = 0 0.8e-3 0.5e-3 1.2e-3 0.7e-3 0.4e-3/' -e "s/^mtl_skin = .*/mtl_skin = $x/" -e 's/^frequency = .*/frequency = 1e6 1e8 1/' "$SRC/mtl_skin.peec" > "$WORK/mtl_hf.peec"
	run mtl_hf.peec
	mtlzs "$WORK/peec.s2p" > "$WORK/mtl_hf$x.txt"
done
paste -d' ' "$WORK/mtl_hf0.txt" "$WORK/mtl_hf1.txt" | awk '{for (i = 2; i <= 6; i += 2) {e = sqrt((($i - $(i + 7)) ^ 2) + (($(i + 1) - $(i + 8)) ^ 2)) / $i; if (e > m[NR]) m[NR] = e}}
	END {ok = (NR == 2) && (m[2] <= 0.03) && (m[1] >= 5 * m[2]); printf "%-24s |dZ|/R 1 MHz=%.3e 100 MHz=%.3e -> %s (<= 0.03, ratio >= 5)\n", "mtl skin HF limit", m[1], m[2], ok ? "OK" : "NG"; exit ok ? 0 : 1}' || status=1
# (5) mtl_skin = 0 は省略時と同じ、拒否 : σ なし、シールドの厚さなし、厚さ 0、0 / 1 以外、断面なし
mtlbad=0
run mtl_sk0.peec
cp "$WORK/peec.s2p" "$WORK/mtl_x.s2p"
sed 's/^mtl_skin = 1/mtl_skin = 0/' "$SRC/mtl_skin.peec" > "$WORK/mtl_sk00.peec"
run mtl_sk00.peec
cmp -s "$WORK/peec.s2p" "$WORK/mtl_x.s2p" || mtlbad=1
for ed in '/^mtl_sigma/d' 's/^\(mtl_ref = shield 2.5e-3\) .*/\1/' 's/^\(mtl_ref = shield 2.5e-3\) .*/\1 0/' 's/^mtl_skin = 1/mtl_skin = 2/' '/^mtl_wire/d; /^mtl_ref/d; /^mtl_sigma/d'; do
	sed "$ed" "$SRC/mtl_skin.peec" > "$WORK/mtl_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1) && mtlbad=1
	grep -q '\*\*\*.*mtl' "$WORK/mtl_bad.out" || mtlbad=1
done
if [ "$mtlbad" = 0 ]; then
	printf "%-24s -> OK (0 is the default, 5/5 malformed inputs rejected)\n" "mtl skin guard"
else
	printf "%-24s -> NG\n" "mtl skin guard" >&2
	status=1
fi

# (cd) 無損失の mtl の SPICE 出力 (mtl_spice.peec の先頭コメント)
# cirsim <netlist> <Touchstone> : 素子を SPICE の定義どおりに組んだ複素 MNA で全ポートの S を求め、
# Touchstone (RI、周波数はそこから取る) と比べて「要素の数 差の最大値」を出す。z0 は全ポート共通
cirsim() {
	mtlnum "$2" > "$WORK/cirsim.txt"
	awk '
		function nd(s) {if (s == "0") return 0; if (!(s in id)) id[s] = ++N; return id[s]}
		function st(i, j, x, y) {if ((i > 0) && (j > 0)) {a[i,j] += x; b[i,j] += y}}
		# 端子 p q の電圧を行 r に x + jy 倍で入れる / 枝電流 r を KCL に
		function rv(r, p, q, x, y) {st(r, p, x, y); st(r, q, -x, -y)}
		function kcl(r, p, q) {st(p, r, 1, 0); st(q, r, -1, 0)}
		function adm(p, q, x, y) {st(p, p, x, y); st(q, q, x, y); st(p, q, -x, -y); st(q, p, -x, -y)}
		FNR == NR {
			if (/^\* port /) {np++; pa[np] = $5; pb[np] = $6; z0 = $9; next}
			if (/^[*.]/ || (NF == 0)) next;
			n++; nm[n] = $1; t = ty[n] = substr($1, 1, 1);
			if ((t == "R") || (t == "C") || (t == "L") || (t == "V")) {p1[n] = nd($2); p2[n] = nd($3); v[n] = $4}
			else if (t == "E") {p1[n] = nd($2); p2[n] = nd($3); p3[n] = nd($4); p4[n] = nd($5); v[n] = $6}
			else if (t == "F") {p1[n] = nd($2); p2[n] = nd($3); vc[n] = $4; v[n] = $5}
			else if (t == "T") {p1[n] = nd($2); p2[n] = nd($3); p3[n] = nd($4); p4[n] = nd($5); sub("Z0=", "", $6); sub("TD=", "", $7); v[n] = $6; td[n] = $7}
			else bad = 1;
			next
		}
		{d[++nv] = $1}
		END {
			PI = atan2(0, -1);
			for (i = 1; i <= np; i++) {pa[i] = nd(pa[i]); pb[i] = nd(pb[i])}
			M = N;
			for (e = 1; e <= n; e++) if (ty[e] ~ /[LVET]/) {br[nm[e]] = M + 1; M += (ty[e] == "T") ? 2 : 1}
			per = 1 + (2 * np * np);
			for (k = 0; (k * per) < nv; k++) {
				w = 2 * PI * d[(k * per) + 1];
				for (i = 1; i <= M; i++) for (j = 1; j <= M + np; j++) a[i,j] = b[i,j] = 0;
				for (e = 1; e <= n; e++) {
					t = ty[e]; r = br[nm[e]];
					if (t == "R") adm(p1[e], p2[e], 1 / v[e], 0);
					else if (t == "C") adm(p1[e], p2[e], 0, w * v[e]);
					else if (t == "L") {kcl(r, p1[e], p2[e]); rv(r, p1[e], p2[e], 1, 0); st(r, r, 0, -w * v[e])}
					else if (t == "V") {kcl(r, p1[e], p2[e]); rv(r, p1[e], p2[e], 1, 0)}
					else if (t == "E") {kcl(r, p1[e], p2[e]); rv(r, p1[e], p2[e], 1, 0); rv(r, p3[e], p4[e], -v[e], 0)}
					else if (t == "F") {if (!(vc[e] in br)) bad = 1; st(p1[e], br[vc[e]], v[e], 0); st(p2[e], br[vc[e]], -v[e], 0)}
					else {
						# ABCD : V1 = c V2 - j Z0 s I2、I1 = j s/Z0 V2 - c I2 (I はどちらも流れ込む向き)
						c = cos(w * td[e]); s = sin(w * td[e]); q = r + 1;
						kcl(r, p1[e], p2[e]); kcl(q, p3[e], p4[e]);
						rv(r, p1[e], p2[e], 1, 0); rv(r, p3[e], p4[e], -c, 0); st(r, q, 0, v[e] * s);
						st(q, r, v[e], 0); rv(q, p3[e], p4[e], 0, -s); st(q, q, v[e] * c, 0)
					}
				}
				for (i = 1; i <= np; i++) {adm(pa[i], pb[i], 1 / z0, 0); st(pa[i], M + i, 1, 0); st(pb[i], M + i, -1, 0)}
				for (i = 1; i <= M; i++) {
					m = i; for (r = i + 1; r <= M; r++) if (((a[r,i] ^ 2) + (b[r,i] ^ 2)) > ((a[m,i] ^ 2) + (b[m,i] ^ 2))) m = r;
					for (j = i; j <= M + np; j++) {t = a[i,j]; a[i,j] = a[m,j]; a[m,j] = t; t = b[i,j]; b[i,j] = b[m,j]; b[m,j] = t}
					g = (a[i,i] ^ 2) + (b[i,i] ^ 2);
					# 回路の行列は疎なので、ピボット行の 0 でない列だけを引く
					nz = 0; for (j = i; j <= M + np; j++) if ((a[i,j] != 0) || (b[i,j] != 0)) cl[++nz] = j;
					for (r = 1; r <= M; r++) {
						if ((r == i) || ((a[r,i] == 0) && (b[r,i] == 0))) continue;
						x = ((a[r,i] * a[i,i]) + (b[r,i] * b[i,i])) / g; y = ((b[r,i] * a[i,i]) - (a[r,i] * b[i,i])) / g;
						for (t = 1; t <= nz; t++) {j = cl[t]; a[r,j] -= (x * a[i,j]) - (y * b[i,j]); b[r,j] -= (x * b[i,j]) + (y * a[i,j])}
					}
				}
				for (i = 1; i <= np; i++) for (j = 1; j <= np; j++) {
					x = y = 0;
					for (s = 1; s >= -1; s -= 2) {
						r = (s > 0) ? pa[i] : pb[i]; if (r == 0) continue;
						g = (a[r,r] ^ 2) + (b[r,r] ^ 2);
						x += s * ((a[r,M + j] * a[r,r]) + (b[r,M + j] * b[r,r])) / g; y += s * ((b[r,M + j] * a[r,r]) - (a[r,M + j] * b[r,r])) / g
					}
					# 単位電流 + 並列 z0 で励振 : S_ij = 2 V_i/z0 - δ_ij
					o = (k * per) + 2 + (2 * (((i - 1) * np) + (j - 1)));
					g = sqrt((((2 * x / z0) - ((i == j) ? 1 : 0) - d[o]) ^ 2) + (((2 * y / z0) - d[o + 1]) ^ 2)); if (!(g <= mx)) mx = g; cnt++
				}
			}
			printf "%d %.3e\n", bad ? -1 : cnt, mx
		}' "$1" "$WORK/cirsim.txt"
}
cp "$SRC/mtl_spice.peec" "$WORK/"
run mtl_spice.peec
set -- $(cirsim "$WORK/peec.cir" "$WORK/peec.s3p")
tlok "mtl spice S (netlist)" "$1" 45 "$2" 1e-8
printf 'OpenPEEC 1 0\ntitle = homogeneous bundle\nspice = 1\nmtl = 0.3 0 0 1 5 2 6 3 7 4 8\nmtl_wire = 0 1e-3 0.3e-3 1e-3 1e-3 0.3e-3 2.2e-3 1.4e-3 0.4e-3 0.4e-3 2e-3 0.3e-3\nmtl_ref = plane\nmtl_er = 2.3\nresistor = 7 0 75\nresistor = 8 6 200\nport = 1 0 50\nport = 2 0 50\nport = 3 0 50\nport = 4 0 50\nport = 5 0 50\nport = 6 0 50\nfrequency = 1e7 1e9 3 log\nend\n' > "$WORK/mtl_sph.peec"
run mtl_sph.peec
set -- $(cirsim "$WORK/peec.cir" "$WORK/peec.s6p")
tlok "mtl spice S (homog.)" "$1" 144 "$2" 1e-8
set -- $(awk '/^TM/ {sub("TD=", "", $7); e = ($7 / (0.3 * sqrt(2.3) / 299792458)) - 1; if (e < 0) e = -e; if (!(e <= mx)) mx = e; n++} END {printf "%d %.3e\n", n, mx}' "$WORK/peec.cir")
tlok "mtl spice modal delay" "$1" 4 "$2" 1e-9
# 損失のある線路 (spice = 1 kmin 分割数) : 分割数の 2 乗で元の S に近づく
for x in 1 2; do
	printf 'OpenPEEC 1 0\ntitle = lossy coupled lines\nspice = 1 0 %d\nmtl = 0.1 5 0 1 3 2 4\nmtl_l = 3.5e-7 0.8e-7 3e-7\nmtl_c = 1.1e-10 -0.2e-10 1.3e-10\nmtl_r = 3 0.5 4\nmtl_rs = 1.2e-3 0.2e-3 1.5e-3\nmtl_g = 1e-3 -2e-4 1.5e-3\nmtl_tand = 0.03\nmtl_diel = 1e8 1e7 1e9\ntline = 4 0 6 0 rlgc 0.05 1 2.5e-7 0 1e-10 1e-3 0 1\nresistor = 5 0 20\nport = 1 0 50\nport = 2 0 50\nport = 3 0 50\nport = 6 0 50\nfrequency = 3e7 1e8 1\nend\n' $x > "$WORK/mtl_sl$x.peec"
	run mtl_sl$x.peec
	cirsim "$WORK/peec.cir" "$WORK/peec.s4p" > "$WORK/mtl_sl$x.txt"
done
set -- $(cat "$WORK/mtl_sl1.txt" "$WORK/mtl_sl2.txt")
awk -v n="$(($1 + $3))" -v a="$2" -v b="$4" 'BEGIN {ok = (n == 64) && (b <= 1e-3) && (a >= 3.5 * b); printf "%-24s 1 section=%s 2 sections=%s -> %s (<= 1e-3, ratio >= 3.5)\n", "lossy line spice S", a, b, ok ? "OK" : "NG"; exit ok ? 0 : 1}' || status=1
# 厳密な内部インピーダンスの線路 (mtl_skin = 1 の 2 導体 + 同軸 + 一定減衰) : RL 分枝の和への当てはめ
for x in 1 2; do
	printf 'OpenPEEC 1 0\ntitle = exact conductor impedance\nspice = 1 0 %d\nmtl = 0.15 0 0 1 3 2 4\nmtl_wire = 0.9e-3 0 0.5e-3 -0.7e-3 0.6e-3 0.4e-3\nmtl_ref = shield 2.5e-3 0.2e-3\nmtl_sigma = 5.8e7 3e7\nmtl_skin = 1\ntline = 3 0 5 0 coax 0.1 0.45e-3 1.47e-3 1.6e-3 5.8e7 2.25 0 3e7\ntline = 4 0 6 0 75 3e-10 1\nport = 1 0 50\nport = 2 0 50\nport = 5 0 50\nport = 6 0 50\nfrequency = 1e7 2e8 1\nend\n' $x > "$WORK/mtl_sx$x.peec"
	run mtl_sx$x.peec
	cirsim "$WORK/peec.cir" "$WORK/peec.s4p" > "$WORK/mtl_sx$x.txt"
done
set -- $(cat "$WORK/mtl_sx1.txt" "$WORK/mtl_sx2.txt")
awk -v n="$(($1 + $3))" -v a="$2" -v b="$4" 'BEGIN {ok = (n == 64) && (b <= 1e-3) && (a >= 3.5 * b); printf "%-24s 1 section=%s 2 sections=%s -> %s (<= 1e-3, ratio >= 3.5)\n", "exact line spice S", a, b, ok ? "OK" : "NG"; exit ok ? 0 : 1}' || status=1
mtlbad=0
for ed in 's/^mtl_c = .*/&\nmtl_r = 1 0 1 0 0 1/' 's/^mtl_c = .*/&\nmtl_tand = 0.01/' 's/^mtl_c = .*/&\nmtl_rs = 1e-3 0 1e-3 0 0 1e-3/' 's/^mtl_c = .*/&\nmtl_g = 1e-4 0 1e-4 0 0 1e-4/'; do
	sed "$ed" "$SRC/mtl_spice.peec" > "$WORK/mtl_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1) && mtlbad=1
	grep -q '\*\*\* spice = 1 requires lossless mtl' "$WORK/mtl_bad.out" || mtlbad=1
done
# 分割数があっても書けないもの : 分散の無い tanδ (2 通り)、内部リアクタンスの無い √f、分割数 0
for ed in '/^mtl_diel/d' 's/ 1e-3 0 1$/ 1e-3 0.01 1/' 's/ 1e-3 0 1$/ 1e-3 0 0/' 's/^spice = .*/spice = 1 0 0/'; do
	sed "$ed" "$WORK/mtl_sl2.peec" > "$WORK/mtl_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1) && mtlbad=1
	grep -q '\*\*\*.*spice' "$WORK/mtl_bad.out" || mtlbad=1
done
if [ "$mtlbad" = 0 ]; then
	printf "%-24s -> OK (8/8 unsupported lines rejected)\n" "mtl spice guard"
else
	printf "%-24s -> NG\n" "mtl spice guard" >&2
	status=1
fi

# (ce) 線路の誘電体の因果的な分散 (tline_diel / mtl_diel)。tline_diel.peec の先頭コメント (1) - (4)
run_diel() { run "$1"; cp "$csv" "$WORK/$2"; }
cp "$SRC/tline_diel.peec" "$WORK/"
run_diel tline_diel.peec zin_diel.csv
set -- $(awk -F, '
	# Debye 極の和 (中点則) : FR + j FI
	function deb(f,   k, x, d) {FR = FI = 0; for (k = 0; k < 4000; k++) {x = f / (10 ^ (4 + (8 * (k + 0.5) / 4000))); d = 1 + (x * x); FR += 1 / d; FI -= x / d}}
	function csq(ar, ai,   m, t) {m = sqrt(sqrt((ar * ar) + (ai * ai))); t = atan2(ai, ar) / 2; SR = m * cos(t); SI = m * sin(t)}
	BEGIN {PI = atan2(0, -1); deb(1e9); r0 = FR; i0 = FI}
	NR > 1 {
		w = 2 * PI * $2; deb($2); b = -0.02 / i0; a = 1 - (b * r0); er = a + (b * FR); ei = b * FI;      # ε(f)/ε(f0)
		if (!(er < last || NR == 2)) bad = 1; last = er;
		zr = 5 + (1e-3 * sqrt($2)); zi = (1e-3 * sqrt($2)) + (w * 2.5e-7); yr = -w * 1e-10 * ei; yi = w * 1e-10 * er;
		m = (yr * yr) + (yi * yi); csq(((zr * yr) + (zi * yi)) / m, ((zi * yr) - (zr * yi)) / m); cr = SR; ci = SI;
		csq((zr * yr) - (zi * yi), (zr * yi) + (zi * yr)); x = 0.6 * SR; y = 0.6 * SI;
		# Zin = Zc (1 + ρ)/(1 - ρ)、ρ = (100 - Zc)/(100 + Zc) e^{-2γl}
		nr = 100 - cr; dr = 100 + cr; m = (dr * dr) + (ci * ci); pr = ((nr * dr) - (ci * ci)) / m; pi = ((-ci * dr) - (nr * ci)) / m;
		t = exp(-x); gr = t * ((pr * cos(y)) + (pi * sin(y))); gi = t * ((pi * cos(y)) - (pr * sin(y)));
		m = ((1 - gr) ^ 2) + (gi * gi); qr = (1 - (gr * gr) - (gi * gi)) / m; qi = 2 * gi / m;
		er = (cr * qr) - (ci * qi); ei = (cr * qi) + (ci * qr);
		e = sqrt((($3 - er) ^ 2) + (($4 - ei) ^ 2)) / sqrt((er * er) + (ei * ei)); if (!(e <= mx)) mx = e; n++
	}
	END {printf "%d %.3e\n", bad ? -1 : n, mx}' "$csv")
tlok "tline diel Zin (Debye)" "$1" 9 "$2" 1e-6
sed 's/^frequency = .*/frequency = 1e9 1e9 0/' "$SRC/tline_diel.peec" > "$WORK/diel_f0.peec"
sed '/^tline_diel/d' "$WORK/diel_f0.peec" > "$WORK/diel_c0.peec"
run_diel diel_f0.peec zin_diel_f0.csv
run diel_c0.peec
set -- $(mtldiff "$WORK/zin_diel_f0.csv" "$csv")
tlok "tline diel = tanD at f0" "$1" 1 "$2" 1e-12
sed 's/^tline = .*/mtl = 0.3 0 0 1 2\nmtl_l = 2.5e-7\nmtl_c = 1e-10\nmtl_r = 5\nmtl_rs = 1e-3\nmtl_tand = 0.02/; s/^tline_diel/mtl_diel/' "$SRC/tline_diel.peec" > "$WORK/diel_mtl.peec"
run diel_mtl.peec
set -- $(mtldiff "$WORK/zin_diel.csv" "$csv")
tlok "mtl diel = tline diel" "$1" 9 "$2" 1e-9
for x in 0 1; do
	{ printf 'OpenPEEC 1 0\ntitle = coated pair\nmtl = 0.3 0 0 1 3 2 4\nmtl_wire = 0 1.5e-3 0.5e-3 2.2e-3 1.8e-3 0.4e-3\nmtl_ref = plane\nmtl_er = 2.5\nmtl_tand = 0.02\nmtl_diel = 1e9\n'
	[ "$x" = 1 ] && echo 'mtl_coat = 0.8e-3 2.5 0.7e-3 2.5'
	printf 'resistor = 3 0 100\nresistor = 4 0 30\nport = 1 0 50\nport = 2 0 50\nfrequency = 1e6 1e10 8 log\nend\n'; } > "$WORK/diel_coat.peec"
	run_diel diel_coat.peec "zin_diel_coat$x.csv"
done
set -- $(mtldiff "$WORK/zin_diel_coat0.csv" "$WORK/zin_diel_coat1.csv")
tlok "mtl diel with coats" "$1" 18 "$2" 1e-7
for x in 0 1; do
	{ printf 'OpenPEEC 1 0\ntitle = dielectric loss, transmission\ntransient = 1\ntline = 1 0 2 0 rlgc 1 0 2.5e-7 0 1e-10 0 0.05\n'  # 刻みが粗いと直流側の外挿の誤差が残る (20 MHz で 2.8e-3)
	[ "$x" = 1 ] && echo 'tline_diel = 1e9'
	printf 'port = 1 0 50\nport = 2 0 50\nfrequency = 1e7 2.048e10 2047\nend\n'; } > "$WORK/diel_tr.peec"
	run diel_tr.peec
	# 波面 : 掃引の上限 (20.48 GHz) の C(f) での遅延より 2 % 早い時刻まで
	awk -F, -v x="$x" '($1 == "S") && ($2 == 2) && ($3 == 1) {v = ($5 < 0) ? -$5 : $5; if (v > pk) pk = v; if (($4 < 0.98 * 5e-9 * (x ? sqrt(1 - (0.05 * 2 * log(20.48) / 3.13)) : 1)) && (v > pre)) pre = v}
		END {printf "%.3e\n", (pk > 0.1) ? (pre / pk) : 1}' "$WORK/tran.csv" > "$WORK/diel_pre$x.txt"
done
awk -v a="$(cat "$WORK/diel_pre0.txt")" -v b="$(cat "$WORK/diel_pre1.txt")" 'BEGIN {
	ok = (b + 0 <= 2e-3) && (a + 0 >= 5 * b);
	printf "%-24s precursor/peak constant=%s, dispersive=%s -> %s (<= 2e-3, ratio >= 5)\n", "tline diel causality", a, b, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' || status=1
mtlbad=0
for ed in 's/ 0.02 1$/ 0 1/' 's/^tline_diel = .*/tline_diel = 1e3 1e4 1e12/' 's/^tline_diel = .*/tline_diel = 1e9 1e4/' 's/ 0.02 1$/ 0.5 1/' 's/^tline = .*/tline = 1 0 2 0 50 1e-9/' '/^tline = /d'; do
	sed "$ed" "$SRC/tline_diel.peec" > "$WORK/mtl_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1) && mtlbad=1
	grep -q '\*\*\*.*tline_diel' "$WORK/mtl_bad.out" || mtlbad=1
done
for ed in '/^mtl_tand/d' 's/^mtl_tand = .*/mtl_tand = 0.5/'; do
	sed "$ed" "$WORK/diel_mtl.peec" > "$WORK/mtl_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1) && mtlbad=1
	grep -q '\*\*\*.*mtl_diel' "$WORK/mtl_bad.out" || mtlbad=1
done
if [ "$mtlbad" = 0 ]; then
	printf "%-24s -> OK (8/8 malformed inputs rejected)\n" "line diel guard"
else
	printf "%-24s -> NG\n" "line diel guard" >&2
	status=1
fi

# (cf) 相対誤差の重み (vfweight = 1)。vectfit_weight.peec の先頭コメント (1) - (3)
# vfrel : vfit.csv の 1 ポートの Y と 1/Zin (zin.csv) の相対誤差の最大値
vfrel() {
	awk -F, 'FNR == NR {if ($1 == "pole") {n++; ar[n] = $5; ai[n] = $6} if ($1 == "residue") {rr[$4] = $5; ri[$4] = $6} if ($1 == "d") dd = $5; if ($1 == "e") ee = $5; next}
	FNR > 1 {
		w = 8 * atan2(1, 1) * $2; x = dd; y = w * ee;
		for (k = 1; k <= n; k++) {g = (ar[k] ^ 2) + ((w - ai[k]) ^ 2); x += ((-rr[k] * ar[k]) + (ri[k] * (w - ai[k]))) / g; y += ((-ri[k] * ar[k]) - (rr[k] * (w - ai[k]))) / g}
		m = ($3 ^ 2) + ($4 ^ 2); e = sqrt(((x - ($3 / m)) ^ 2) + ((y + ($4 / m)) ^ 2)) * sqrt(m); if (!(e <= mx)) mx = e; c++
	} END {printf "%.4e\n", (c == 141) ? mx : 1e9}' "$WORK/vfit.csv" "$csv"
}
cp "$SRC/vectfit_weight.peec" "$WORK/"
run vectfit_weight.peec
vfw1=$(vfrel)
vfwl=$(awk '/max relative error/ {print $NF}' "$log")
sed 's/^vfweight = 1/vfweight = 0/' "$SRC/vectfit_weight.peec" > "$WORK/vfw0.peec"
run vfw0.peec
vfw0=$(vfrel)
cp "$WORK/vfit.csv" "$WORK/vfit_w0.csv"
awk -v a="$vfw1" -v b="$vfw0" -v l="$vfwl" 'BEGIN {
	d = (l / a) - 1; if (d < 0) d = -d; ok = (a + 0 <= 1e-3) && (b >= 20 * a) && (d <= 1e-3);
	printf "%-24s max rel err 1/|Y|=%s uniform=%s -> %s (<= 1e-3, ratio >= 20)\n", "vfweight relative", a, b, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' || status=1
sed 's/^vectfit = .*/&\nvfweight = 1/' "$SRC/vectfit_pi.peec" > "$WORK/vfw_pi.peec"
run vfw_pi.peec
awk -F, '$1 == "pole" {n++; if ($6 == 0) {er = -2e9; ei = 0} else {er = -1e9; ei = ($6 > 0) ? 1e9 : -1e9} e = sqrt((($5 - er) ^ 2) + (($6 - ei) ^ 2)) / 1e9; if (!(e <= mx)) mx = e}
	END {ok = (n == 3) && (mx <= 1e-6); printf "%-24s poles=%d max rel err=%.3e -> %s (<= 1e-6)\n", "vfweight exact poles", n, mx, ok ? "OK" : "NG"; exit ok ? 0 : 1}' "$WORK/vfit.csv" || status=1
vfwbad=0
sed '/^vfweight/d' "$SRC/vectfit_weight.peec" > "$WORK/vfwd.peec"
run vfwd.peec
cmp -s "$WORK/vfit.csv" "$WORK/vfit_w0.csv" || vfwbad=1
for ed in 's/^vfweight = 1/vfweight = 2/' '/^vectfit/d'; do
	sed "$ed" "$SRC/vectfit_weight.peec" > "$WORK/vfw_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 vfw_bad.peec > vfw_bad.out 2>&1) && vfwbad=1
	grep -q '\*\*\*.*vfweight' "$WORK/vfw_bad.out" || vfwbad=1
done
if [ "$vfwbad" = 0 ]; then
	printf "%-24s -> OK (0 is the default, 2/2 malformed inputs rejected)\n" "vfweight default/guard"
else
	printf "%-24s -> NG\n" "vfweight default/guard" >&2
	status=1
fi
# (4) 受動化の重み : Y = g1 - gp B(f1) + g2 B(f2)、B(f0) = jw 2a / (w0^2 - w^2 + jw 2a)。Re Y(f1) = -0.5 uS で非受動
awk 'BEGIN {
	print "# hz y ri r 1"; for (k = -4; k <= 124; k++) {
		f = 10 ^ (2 + (k / 20)); r = 1e-6; i = 0;
		for (q = 1; q <= 2; q++) {f0 = (q == 1) ? 3e4 : 1e7; g = (q == 1) ? -1.5e-6 : 1e-2; b = f * f0; a = (f0 * f0) - (f * f); m = (a * a) + (b * b); r += g * b * b / m; i += g * b * a / m}
		printf "%.15e %.15e %.15e\n", f, r, i
	}
}' > "$WORK/vfw_act.y1p"
for x in "0 1" "0 2" "1 2"; do
	set -- $x
	printf 'OpenPEEC 1 0\ntitle = weighted passivity enforcement\nvectfit = 4 Y 20\nvfweight = %s\nvfpassive = %s\nsparam = vfw_act.y1p 1 0\nport = 1 0 50\nfrequency = 1e2 1e8 120 log\nend\n' $1 $2 > "$WORK/vfw_act.peec"
	run vfw_act.peec
	cp "$WORK/vfit.csv" "$WORK/vfw_$1$2.csv"
done
# 帯域の点での変化の 2 乗和 : 一様 (u) と 1/|Y|^2 (w)
awk -F, 'FNR == 1 {q++} $1 == "pole" {ar[q,$4] = $5; ai[q,$4] = $6} $1 == "residue" {rr[q,$4] = $5; ri[q,$4] = $6} $1 == "d" {dd[q] = $5} $1 == "e" {ee[q] = $5}
	END {
		for (k = 0; k <= 120; k++) {
			w = 8 * atan2(1, 1) * (10 ^ (2 + (k / 20)));
			for (q = 1; q <= 3; q++) {
				x[q] = dd[q]; y[q] = w * ee[q];
				for (n = 1; n <= 4; n++) {g = (ar[q,n] ^ 2) + ((w - ai[q,n]) ^ 2); x[q] += ((-rr[q,n] * ar[q,n]) + (ri[q,n] * (w - ai[q,n]))) / g; y[q] += ((-ri[q,n] * ar[q,n]) - (rr[q,n] * (w - ai[q,n]))) / g}
				if ((k == 0) || (x[q] < mn[q])) mn[q] = x[q]
			}
			for (q = 2; q <= 3; q++) {t = ((x[q] - x[1]) ^ 2) + ((y[q] - y[1]) ^ 2); u[q] += t; v[q] += t / ((x[1] ^ 2) + (y[1] ^ 2))}
		}
		a = sqrt(v[3] / v[2]); b = sqrt(u[2] / u[3]); ok = (mn[1] < -3e-7) && (mn[2] > -1e-9) && (mn[3] > -1e-9) && (a <= 0.95) && (b <= 0.95);
		printf "%-24s weighted change ratio=%.3f uniform change ratio=%.3f -> %s (each optimal in its own norm, <= 0.95)\n", "vfweight passive", a, b, ok ? "OK" : "NG"; exit ok ? 0 : 1
	}' "$WORK/vfw_01.csv" "$WORK/vfw_02.csv" "$WORK/vfw_12.csv" || status=1

# (cj) 断面が矩形の導体 (mtl_bar)。mtl_bar.peec の先頭コメント (1) - (5)
# mtlbar <導体数> <mtl_bar> <mtl_ref> : 1 点だけ解いて「l.. c.. r.. rs..」(下三角) を 1 行に並べる
mtlbar() {
	awk -v n="$1" -v b="$2" -v r="$3" 'BEGIN {
		printf "OpenPEEC 1 0\ntitle = section\nmtl = 1 0 0"; for (i = 1; i <= n; i++) printf " %d %d", i, n + i;
		printf "\nmtl_bar = %s\nmtl_ref = %s\nmtl_sigma = 5.8e7\nport = 1 0 50\nfrequency = 1e6 1e6 0\nend\n", b, r
	}' > "$WORK/mtl_one.peec"
	run mtl_one.peec
	awk '$1 ~ /^mtl_(l|c|r|rs)$/ {for (i = 3; i <= NF; i++) printf "%s ", $i} END {print ""}' "$log"
}
{
	mtlbar 1 "0 0 1e-3 1e-3" "bar 0.2 0 1e-3 1e-3"
	mtlbar 1 "-0.7e-3 0 1e-3 1e-8" "bar 0.7e-3 0 1e-3 1e-8"
	mtlbar 2 "0 0.1 2.5e-4 2.5e-4 0.1 0.1 2.5e-4 2.5e-4" plane
	mtlbar 1 "0 0.7e-3 1e-3 0.3e-3" plane
	mtlbar 1 "0 0.7e-3 1e-3 0.3e-3" "bar 0 -0.7e-3 1e-3 0.3e-3"
	mtlbar 2 "0 0.7e-3 1e-3 0.3e-3 1.5e-3 0.9e-3 0.6e-3 0.8e-3" plane
	mtlbar 2 "0 0.701e-3 0.998e-3 0.298e-3 1.5e-3 0.901e-3 0.598e-3 0.798e-3" plane
	mtlbar 2 "0 0.699e-3 1.002e-3 0.302e-3 1.5e-3 0.899e-3 0.602e-3 0.802e-3" plane
} > "$WORK/mtl_bar.txt"
set -- $(awk '
	function agm(a, b,   t) {while (((a / b) - 1) ^ 2 > 1e-28) {t = (a + b) / 2; b = sqrt(a * b); a = t} return a}
	function chk(k, a, b,   e) {e = (a / b) - 1; if (e < 0) e = -e; if (!(e <= mx[k])) mx[k] = e; nn[k]++}
	{for (i = 1; i <= NF; i++) v[NR,i] = $i}
	END {
		PI = 4 * atan2(1, 1); MU = 4e-7 * PI; ks = sqrt(PI * MU / 5.8e7); a = 1e-3; r = (3.6256099082219083 ^ 2) / (4 * (PI ^ 1.5)) * a;
		chk(1, v[1,1], MU / PI * log(0.2 / r)); chk(1, v[1,3], 2 / (5.8e7 * a * a)); chk(2, v[1,4], 2 * ks / (PI * a));
		k = 0.4 / 2.4; chk(3, v[2,1], MU * agm(1, k) / agm(1, sqrt(1 - (k * k))));       # K(k) = π/(2 agm(1, k~))
		chk(1, v[3,2], MU / (4 * PI) * log(5)); chk(1, 2 * v[4,1], v[5,1]);
		for (i = 1; i <= 3; i++) chk(2, v[6,9 + i], ks * (v[7,i] - v[8,i]) / (2e-6 * MU));
		# L C = 1/c0^2 (2 x 2)
		for (i = 0; i < 2; i++) for (j = 0; j < 2; j++) {s = (v[6,1 + i] * v[6,4 + j]) + (v[6,2 + i] * v[6,5 + j]); e = (s * (299792458 ^ 2)) - ((i == j) ? 1 : 0); if (e < 0) e = -e; if (!(e <= mx[4])) mx[4] = e; nn[4]++}
		printf "%d %.3e %d %.3e %d %.3e %d %.3e\n", nn[1], mx[1], nn[2], mx[2], nn[3], mx[3], nn[4], mx[4]
	}' "$WORK/mtl_bar.txt")
tlok "mtl bar L R (exact)" "$1" 4 "$2" 1e-5
tlok "mtl bar Rs (exact)" "$3" 4 "$4" 2e-3
tlok "mtl bar strips (K/K')" "$5" 1 "$6" 1e-4
tlok "mtl bar L C" "$7" 4 "$8" 1e-8
mtlbad=0
cp "$SRC/mtl_bar.peec" "$WORK/"
run mtl_bar.peec
for ed in 's/^mtl_bar = .*/&\nmtl_wire = 0 1e-3 1e-4 1e-3 1e-3 1e-4/' 's/^mtl_er = .*/mtl_skin = 1/; /^mtl_sigma/d' 's/^mtl_er = .*/mtl_coat = 1e-3 2 1e-3 2/' 's/ 1.5e-3 0.9e-3/ 0.7e-3 0.9e-3/' \
          's/^mtl_bar = 0 0.7e-3/mtl_bar = 0 0.15e-3/' 's/^mtl_ref = .*/mtl_ref = wire 0 -3e-3 1e-3/' 's/^mtl_bar = .*/mtl_wire = 0 1e-3 1e-4 1e-3 1e-3 1e-4/; s/^mtl_ref = .*/mtl_ref = bar 0 -3e-3 1e-3 1e-3/' 's/ 0.8e-3$/ 0/'; do
	sed "$ed" "$SRC/mtl_bar.peec" > "$WORK/mtl_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1) && mtlbad=1
	grep -q '\*\*\*.*mtl' "$WORK/mtl_bad.out" || mtlbad=1
done
if [ "$mtlbad" = 0 ]; then
	printf "%-24s -> OK (8/8 malformed inputs rejected)\n" "mtl bar guard"
else
	printf "%-24s -> NG\n" "mtl bar guard" >&2
	status=1
fi

# (cl) 基板の上の配線 (mtl_sub)。mtl_sub.peec の先頭コメント (1) - (4)
# mtlsub <mtl_bar> <mtl_sub> <mtl_er> <mtl_tand> : C と C tanδ (無ければ 0) を 1 行に
mtlsub() {
	printf 'OpenPEEC 1 0\ntitle = strip\nmtl = 1 0 0 1 3 2 4\nmtl_bar = %s\nmtl_ref = plane\n%s\nmtl_er = %s\nmtl_tand = %s\nport = 1 0 50\nport = 2 0 50\nfrequency = 1e6 1e6 0\nend\n' "$1" "$2" "$3" "$4" > "$WORK/mtl_one.peec"
	[ "$5" = 1 ] && { sed 's/^mtl = .*/mtl = 1 0 0 1 3/; /^port = 2/d' "$WORK/mtl_one.peec" > "$WORK/mtl_one1.peec"; mv "$WORK/mtl_one1.peec" "$WORK/mtl_one.peec"; }
	run mtl_one.peec
	awk '$1 == "mtl_c" {c = $0} $1 == "C*tand" {t = $3} END {sub(/.*= /, "", c); printf "%s %s\n", c, t + 0}' "$log"
}
{
	for w in 1e-3 3e-3; do for er in 1 4.4 10; do
		echo "$w $er 0.01 0.02 $(mtlsub "0 1.000005e-3 $w 1e-8" "mtl_sub = 1e-3 $er 0.02" 1 0.01 1)"
	done; done
} > "$WORK/mtl_sub1.txt"
mtlsub "0 1.1e-3 1e-3 0.2e-3 2e-3 1.4e-3 1e-3 0.2e-3" "mtl_sub = 1e-3 3" 3 0 > "$WORK/mtl_sub2.txt"
mtlsub "0 1.1e-3 1e-3 0.2e-3 2e-3 1.4e-3 1e-3 0.2e-3" "" 3 0 >> "$WORK/mtl_sub2.txt"
# 層が複数、層の中の配線 : 帯の高さ、層の数、(厚さ、εr) ...
for l in "1e-3 2 1e-3 4.4 5e-4 3" "1e-3 2 4e-4 10 6e-4 2.2" "6e-4 1 1e-3 4.4" "6e-4 3 3e-4 2 5e-4 6 3e-4 3"; do
	set -- $l
	ys=$1; shift 2; sub=
	while [ $# -gt 0 ]; do sub="${sub}mtl_sub = $1 $2
"; shift 2; done
	echo "$l $(mtlsub "0 $(awk -v y=$ys 'BEGIN {printf "%.10e", y + 5e-8}') 1e-3 1e-7" "$sub" 1 0 1)"
done > "$WORK/mtl_sub3.txt"
set -- $(awk '
	function chk(k, a, b,   e) {e = (a / b) - 1; if (e < 0) e = -e; if (!(e <= mx[k])) mx[k] = e; nn[k]++}
	# ∫ J_2i J_2j / (x (1 + er coth(2 x h/w))) dx を [0, 60] で求め、その先は漸近形 (±1/(π x²)) で足す
	function setup(   i, m, k, x0, x1, t) {
		G[1] = 0.1834346424956498; G[2] = 0.5255324099163290; G[3] = 0.7966664774136267; G[4] = 0.9602898564975363;
		H[1] = 0.3626837833783620; H[2] = 0.3137066458778873; H[3] = 0.2223810344533745; H[4] = 0.1012285362903763;
		np = 0; x0 = 0; x1 = 1e-5;
		while (x0 < LIM) {
			for (i = 1; i <= 4; i++) for (m = -1; m <= 1; m += 2) {X[++np] = ((x0 + x1) / 2) + (m * G[i] * (x1 - x0) / 2); W[np] = H[i] * (x1 - x0) / 2}
			x0 = x1; x1 = (x1 < 1) ? (2 * x1) : (x1 + 1); if (x1 > LIM) x1 = LIM
		}
		for (i = 1; i <= np; i++) for (m = 0; m < NB; m++) {t = 0; for (k = 0; k < 100; k++) t += cos((2 * m * (k + 0.5) * PI / 100) - (X[i] * sin((k + 0.5) * PI / 100))); J[m,i] = t / 100}
	}
	# 帯の下と上のアドミタンスの和 (βε0 で規格化)。NL 層 (HL, EL)、帯は YS、er > 0 なら 1 層だけの厚さ 1 mm
	function th(x) {return (x > 300) ? 1 : ((1 - exp(-2 * x)) / (1 + exp(-2 * x)))}
	function adm(b, er,   l, y, t, yl, yu, a, c) {
		if (er > 0) return 1 + (er / th(b * 1e-3));
		y = 0; yl = 0;
		for (l = 1; l <= NL; l++) {a = y; c = y + HL[l]; y = c; if (a > YS - 1e-9) continue; if (c > YS) c = YS; t = th(b * (c - a)); yl = (l == 1) ? (EL[l] / t) : (EL[l] * (yl + (EL[l] * t)) / (EL[l] + (yl * t)))}
		yu = 1;
		for (l = NL; l >= 1; l--) {a = y - HL[l]; c = y; y = a; if (c < YS + 1e-9) continue; if (a < YS) a = YS; t = th(b * (c - a)); yu = EL[l] * (yu + (EL[l] * t)) / (EL[l] + (yu * t))}
		return yl + yu
	}
	function cap(w, er,   i, j, k, g, a, c, f) {
		for (i = 0; i < NB; i++) {for (j = 0; j < NB; j++) a[i,j] = ((((i + j) % 2) ? -1 : 1) / (PI * LIM * adm(1e9, er))); a[i,NB] = (i == 0) ? 1 : 0}
		for (k = 1; k <= np; k++) {
			g = W[k] / (X[k] * adm(2 * X[k] / w, er));
			for (i = 0; i < NB; i++) for (j = 0; j < NB; j++) a[i,j] += g * J[i,k] * J[j,k]
		}
		for (i = NB - 1; i > 0; i--) for (k = 0; k < i; k++) {f = a[k,i] / a[i,i]; for (j = 0; j <= NB; j++) a[k,j] -= f * a[i,j]}
		return PI * 8.8541878128e-12 * a[0,NB] / a[0,0]
	}
	BEGIN {PI = 4 * atan2(1, 1); NB = 4; LIM = 60; setup(); mx[1] = mx[2] = mx[3] = mx[4] = 0}
	NR == FNR {c = cap($1, $2); d = (cap($1, $2 * 1.001) - cap($1, $2 * 0.999)) / 0.002; chk(1, $5, c); chk(2, $6, ($3 * (c - d)) + ($4 * d)); next}
	FILENAME ~ /sub2/ {for (i = 1; i <= 3; i++) if (FNR == 1) v[i] = $i; else chk(3, v[i], $i); next}
	{YS = $1; NL = $2; for (i = 1; i <= NL; i++) {HL[i] = $(1 + (2 * i)); EL[i] = $(2 + (2 * i))} chk(4, $(NF - 1), cap(1e-3, 0))}
	END {printf "%d %.3e %d %.3e %d %.3e %d %.3e\n", nn[1], mx[1], nn[2], mx[2], nn[3], mx[3], nn[4], mx[4]}' "$WORK/mtl_sub1.txt" "$WORK/mtl_sub2.txt" "$WORK/mtl_sub3.txt")
tlok "microstrip C (spectral)" "$1" 6 "$2" 1e-4
tlok "microstrip loss weight" "$3" 6 "$4" 2e-4
tlok "microstrip er = air er" "$5" 3 "$6" 1e-8
tlok "microstrip layers" "$7" 4 "$8" 5e-4
# 幅 5 mm の帯の 0.1 um 上に界面 : 薄い膜の極限 (膜の無い 1 層 = 鏡像の級数) に一致し、未知数が幅/隙間に比例して増えない
sbk="0 1.00005e-3 5e-3 1e-7"
set -- $(mtlsub "$sbk" "mtl_sub = 1e-3 4.4" 1 0 1) $(mtlsub "$sbk" "mtl_sub = 1e-3 4.4
mtl_sub = 2e-7 3.5" 1 0 1 || true)
tlok "microstrip thin mask" "$(($# / 2))" 2 "$(awk -v a="$1" -v b="${3:-0}" 'BEGIN {e = (b / a) - 1; printf "%.3e", (e < 0) ? -e : e}')" 3e-4
mtlbad=0
cp "$SRC/mtl_sub.peec" "$WORK/"
run mtl_sub.peec
for ed in 's/^mtl_sub = .*/mtl_sub = 1.02e-3 4.4/' 's/^mtl_sub = .*/mtl_sub = 0 4.4/' 's/^mtl_sub = .*/mtl_sub = 1e-3 0.5/' 's/^mtl_sub = .*/mtl_sub = 1e-3/' 's/^mtl_ref = .*/mtl_ref = bar 0 3e-3 1e-3 1e-3/' \
          's/^mtl_bar = .*/mtl_wire = 0 2e-3 1e-4 1e-3 2e-3 1e-4/'; do
	sed "$ed" "$SRC/mtl_sub.peec" > "$WORK/mtl_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1) && mtlbad=1
	grep -q '\*\*\*.*mtl' "$WORK/mtl_bad.out" || mtlbad=1
done
if [ "$mtlbad" = 0 ]; then
	printf "%-24s -> OK (6/6 malformed inputs rejected)\n" "microstrip guard"
else
	printf "%-24s -> NG\n" "microstrip guard" >&2
	status=1
fi

# (ck) 角線の厳密な表皮効果 (mtl_bar + mtl_skin = 1)。mtl_barskin.peec の先頭コメント (1) - (4)
cp "$SRC/mtl_barskin.peec" "$WORK/"
run mtl_barskin.peec
grep -v '^#' "$WORK/zin.csv" > "$WORK/bk_mid.csv"
sed 's/^frequency = .*/frequency = 1e3 1e3 0/' "$SRC/mtl_barskin.peec" > "$WORK/bk_lo.peec"
run bk_lo.peec
set -- $(awk -F, '
	# 複素対称な N 元の方程式を解き、解の和を返す (sr, si)
	function csum(n,   i, j, k, d, p, q, t, u) {
		for (i = 1; i <= n; i++) {br[i] = 1; bi[i] = 0}
		for (k = 1; k <= n; k++) {
			d = (ar[k,k] ^ 2) + (ai[k,k] ^ 2);
			for (i = k + 1; i <= n; i++) {
				p = ((ar[i,k] * ar[k,k]) + (ai[i,k] * ai[k,k])) / d; q = ((ai[i,k] * ar[k,k]) - (ar[i,k] * ai[k,k])) / d;
				for (j = k + 1; j <= n; j++) {ar[i,j] -= (p * ar[k,j]) - (q * ai[k,j]); ai[i,j] -= (p * ai[k,j]) + (q * ar[k,j])}
				br[i] -= (p * br[k]) - (q * bi[k]); bi[i] -= (p * bi[k]) + (q * br[k])
			}
		}
		sr = si = 0;
		for (k = n; k >= 1; k--) {
			t = br[k]; u = bi[k];
			for (j = k + 1; j <= n; j++) {t -= (ar[k,j] * br[j]) - (ai[k,j] * bi[j]); u -= (ar[k,j] * bi[j]) + (ai[k,j] * br[j])}
			d = (ar[k,k] ^ 2) + (ai[k,k] ^ 2);
			br[k] = ((t * ar[k,k]) + (u * ai[k,k])) / d; bi[k] = ((u * ar[k,k]) - (t * ai[k,k])) / d;
			sr += br[k]; si += bi[k]
		}
	}
	# 1 本を m x m の正方形に分ける。上下対称 (上半分だけが未知数) で、もう 1 本の電流は鏡映の逆符号
	function fila(m, f,   h, n, i, j, x, y, xx, yy, k, l, s, w) {
		h = 1e-3 / m; n = 0; w = 4e-7 * PI * f;        # ω μ0/2π
		for (i = 0; i < m; i++) for (j = 0; j < m / 2; j++) {n++; xx[n] = (-0.5e-3) + ((i + 0.5) * h); yy[n] = (j + 0.5) * h}
		for (k = 1; k <= n; k++) for (l = 1; l <= n; l++) {
			x = xx[k] - xx[l]; y = yy[k] - yy[l];
			s = (k == l) ? 2 * log(0.4470491559 * h) : log((x * x) + (y * y));
			s += log((x * x) + ((yy[k] + yy[l]) ^ 2));
			x = xx[k] - (1.5e-3 - xx[l]);
			s -= log((x * x) + (y * y)) + log((x * x) + ((yy[k] + yy[l]) ^ 2));
			ar[k,l] = (k == l) ? 1 / (5.8e7 * h * h) : 0; ai[k,l] = -w * s / 2
		}
		csum(n);
		# 電流は上下で 2 倍、往復の電圧は 1 本の 2 倍 : Z = 2 / (2 (sr + j si))
		s = (sr * sr) + (si * si); zr = sr / s; zi = -si / s
	}
	function rel(a, b, c, d) {return sqrt((((a - c) ^ 2) + ((b - d) ^ 2)) / ((c * c) + (d * d)))}
	BEGIN {PI = 4 * atan2(1, 1)}
	$1 + 0 <= 0 {next}
	FNR == NR {f[++n] = $2; re[n] = ($3 - 1e-9) / 1e-4; im[n] = $4 / 1e-4; next}
	{lr = ($3 - 1e-9) / 1e-4; ll = $4 / (1e-4 * 2 * PI * $2)}
	END {
		# <ln r> : 1 mm 角どうし、中心間 1.5 mm (20 x 20 点の中点則を差の分布の三角形の重みで)
		for (i = 1; i < 400; i++) for (j = 1; j < 400; j++) {
			u = (i / 200) - 1; v = (j / 200) - 1; w = (1 - (u < 0 ? -u : u)) * (1 - (v < 0 ? -v : v));
			gs += w * 0.5 * log(((1.5 + u) ^ 2) + (v * v)); gw += w
		}
		e1 = (lr / (2 / 58)) - 1; e2 = (ll / (4e-7 * (gs / gw - log(0.4470491559)))) - 1;
		if (e1 < 0) e1 = -e1; if (e2 < 0) e2 = -e2; printf "%d %.3e ", (lr > 0) + (ll > 0), (e1 > e2) ? e1 : e2;
		for (k = 1; k <= n; k++) {
			fila(8, f[k]); r1 = zr; i1 = zi; fila(16, f[k]);
			e = rel(re[k], im[k], (4 * zr - r1) / 3, (4 * zi - i1) / 3); if (!(e <= mx)) mx = e
		}
		printf "%d %.3e\n", n, mx
	}' "$WORK/bk_mid.csv" "$WORK/zin.csv")
tlok "bar skin low freq R L" "$1" 2 "$2" 1e-3
tlok "bar skin = filaments" "$3" 2 "$4" 2e-3
# (3) 有限な導電率の地板 = 幅 60 mm 厚さ 20 mm の角線。mtl_skin = 0 の L と Rs も地板に一致すること
for r in 'plane' 'bar 0 -10e-3 60e-3 20e-3'; do
	sed -e 's/^mtl_bar = .*/mtl_bar = 0 0.7e-3 1e-3 0.4e-3/' -e "s/^mtl_ref = .*/mtl_ref = $r/" -e 's/^frequency = .*/frequency = 1e4 1e7 3 log/' "$SRC/mtl_barskin.peec" > "$WORK/bk_pl.peec"
	run bk_pl.peec
	grep -v '^#' "$WORK/zin.csv" > "$WORK/bk_$(echo "$r" | cut -c1-3).csv"
	sed '/^mtl_skin/d' "$WORK/bk_pl.peec" > "$WORK/bk_p0.peec"
	run bk_p0.peec
	awk '$1 ~ /^mtl_(l|rs)$/ {print $3}' "$log" > "$WORK/bk_$(echo "$r" | cut -c1-3).txt"
done
set -- $(awk -F, '$1 + 0 <= 0 {next} FNR == NR {a[$2] = $3; b[$2] = $4; next} ($2 in a) {
		n++; e = sqrt(((($3 - a[$2]) ^ 2) + (($4 - b[$2]) ^ 2)) / ((a[$2] ^ 2) + (b[$2] ^ 2))); if (!(e <= m)) m = e
	} END {printf "%d %.3e\n", n, m}' "$WORK/bk_pla.csv" "$WORK/bk_bar.csv") \
	$(awk 'FNR == NR {a[FNR] = $1; next} {n++; e = ($1 / a[FNR]) - 1; if (e < 0) e = -e; if (!(e <= m)) m = e} END {printf "%d %.3e\n", n, m}' "$WORK/bk_pla.txt" "$WORK/bk_bar.txt")
tlok "bar skin plane = slab" "$1" 4 "$2" 5e-4
tlok "mtl bar plane = slab" "$3" 2 "$4" 5e-4
# (5) 地板のすぐ上の幅の広い箔 : アドミタンスの幅に比例する分 = 平行平板の閉形式。端の寄与の残りは 1/w なので幅 2 通りから補外
for w in 5e-3 10e-3 20e-3; do
	sed -e "s/^mtl_bar = .*/mtl_bar = 0 117.5e-6 $w 35e-6/" -e 's/^mtl_ref = .*/mtl_ref = plane/' -e 's/^mtl_sigma = .*/mtl_sigma = 5.8e7 1e7/' -e 's/^frequency = .*/frequency = 1e6 1e8 2 log/' "$SRC/mtl_barskin.peec" > "$WORK/bk_w.peec"
	run bk_w.peec
	awk -F, -v w=$w '$1 + 0 > 0 {print w, $2, ($3 - 1e-9) / 1e-4, $4 / 1e-4}' "$csv"
done > "$WORK/bk_w.txt"
set -- $(awk '
	# 導体の表面インピーダンス k/σ coth(k t)、k = (1 + j)/δ
	function zsurf(sg, t, f,   d, a, m, c, q) {
		d = 1 / sqrt(PI * f * MU * sg); a = 1 / (sg * d); m = exp(-2 * t / d); c = 2 * t / d;
		q = 1 - (2 * m * cos(c)) + (m * m); cr = (1 - (m * m)) / q; ci = -2 * m * sin(c) / q;
		sr += a * (cr - ci); si += a * (cr + ci)
	}
	{f = $2; k = ++c[f]; m = ($3 * $3) + ($4 * $4); w[f,k] = $1; g[f,k] = $3 / m; b[f,k] = -$4 / m}
	END {
		PI = 4 * atan2(1, 1); MU = 4e-7 * PI;
		for (f in c) {
			for (k = 1; k <= 2; k++) {
				p = (g[f,k + 1] - g[f,k]) / (w[f,k + 1] - w[f,k]); q = (b[f,k + 1] - b[f,k]) / (w[f,k + 1] - w[f,k]);
				m = (p * p) + (q * q); x[k] = p / m; y[k] = -q / m
			}
			sr = 0; si = 2 * PI * f * MU * 1e-4; zsurf(5.8e7, 35e-6, f); zsurf(1e7, 1, f);
			e = sqrt((((2 * x[2]) - x[1] - sr) ^ 2 + ((2 * y[2]) - y[1] - si) ^ 2) / ((sr * sr) + (si * si))); if (!(e <= mx)) mx = e; n++
		}
		printf "%d %.3e\n", n, mx
	}' "$WORK/bk_w.txt")
tlok "bar skin wide foil" "$1" 3 "$2" 2e-3
# (5b) 損失のある地板の上の、幅が高さの 9.2 倍の配線、100 Hz (表皮深さ >> 高さ、電流は一様) : 帯のスペクトル積分
#      L = μ0/2π Re ∫ sinc²(uw/2) [(G - E)/u + 2E/(u + s)] du、s² = u² + jωμσ、G / E = 厚さ方向の平均
sed -e 's/^mtl_bar = .*/mtl_bar = 0 1.0175e-3 9.2e-3 35e-6/' -e 's/^mtl_ref = .*/mtl_ref = plane/' -e 's/^mtl_sigma = .*/mtl_sigma = 5.8e7 1e6/' -e 's/^frequency = .*/frequency = 100 100 0/' "$SRC/mtl_barskin.peec" > "$WORK/bk_lf.peec"
run bk_lf.peec
chk "bar skin lossy plane L" "$(awk -F, '$1 + 0 > 0 {printf "%.8e", $4 / 1e-4 / (800 * atan2(1, 1))}' "$csv")" "$(awk 'BEGIN {
	PI = 4 * atan2(1, 1); MU = 4e-7 * PI; w = 9.2e-3; t = 35e-6; y = 1.0175e-3; k2 = 200 * PI * MU * 1e6; n = 100000; h = 0.02; s = 0;
	for (i = 1; i <= n; i++) {
		v = i * h; u = v / w; q = u * t; a = sin(v / 2) / (v / 2); g = (q < 1e-3) ? 1 - (q / 3) + (q * q / 12) : (2 / q) + (2 * (exp(-q) - 1) / (q * q));
		e = (q < 1e-5) ? 1 : (1 - exp(-q)) / q; e = exp(q - (2 * u * y)) * e * e;
		m = sqrt((u ^ 4) + (k2 * k2)); sr = sqrt((m + (u * u)) / 2); si = k2 / (2 * sr); d = ((u + sr) ^ 2) + (si * si);
		s += ((i == n) ? 1 : (i % 2) ? 4 : 2) * a * a * (((g - e) / u) + (2 * e * (u + sr) / d))
	}
	s += (2 * y) - (t / 3) + (2 / sqrt(2 * k2));      # u = 0 (Simpson 則の端)
	printf "%.8e", MU / (2 * PI) * s * h / 3 / w }')" 1e-4
# (6) 左右対称な 2 本 (基準は幅 1 m) : R が等しい (小さいセルと大きいセルの対の桁落ち)
printf 'OpenPEEC 1 0\ntitle = mirror pair\nmtl = 1e-3 0 0 1 3 2 4\nmtl_bar = -80e-3 1.6e-3 0.2e-3 35e-6 80e-3 1.6e-3 0.2e-3 35e-6\nmtl_ref = bar 0 0 1 35e-6\nmtl_sigma = 5.8e7\nmtl_skin = 1\nresistor = 3 0 1e-9\nresistor = 4 0 1e-9\nport = 1 0 50\nport = 2 0 50\nfrequency = 1e7 1e7 0\nend\n' > "$WORK/bk_sym.peec"
run bk_sym.peec
set -- $(awk -F, '$1 + 0 > 0 {r[++n] = $3} END {e = (r[1] / r[2]) - 1; printf "%d %.3e\n", n, (e < 0) ? -e : e}' "$csv")
tlok "bar skin mirror pair" "$1" 2 "$2" 1e-6
# (7) 一辺が表皮深さの 24000 倍 : 境界要素の Rs sqrt(f) に近づく
sed -e 's/^mtl_bar = .*/mtl_bar = 0 0.1 50e-3 50e-3/' -e 's/^mtl_ref = .*/mtl_ref = plane/' -e 's/^frequency = .*/frequency = 1e9 1e9 0/' "$SRC/mtl_barskin.peec" > "$WORK/bk_hf.peec"
run bk_hf.peec
chk "bar skin HF limit" "$(awk -F, '$1 + 0 > 0 {print ($3 - 1e-9) / 1e-4}' "$csv")" "$(awk '$1 == "mtl_rs" {print $3 * sqrt(1e9)}' "$log")" 0.01
# (8) 幅に比べて隙間が狭すぎる断面は理由を言って拒否する
sed -e 's/^mtl_bar = .*/mtl_bar = 0 0 10e-3 1e-3/' -e 's/^mtl_ref = .*/mtl_ref = bar 0 1.0002e-3 10e-3 1e-3/' "$SRC/mtl_barskin.peec" > "$WORK/mtl_bad.peec"
if (cd "$WORK" && "$PEEC" -n 1 mtl_bad.peec > mtl_bad.out 2>&1); then mtlbad=1; else mtlbad=0; fi
if [ "$mtlbad" = 0 ] && grep -q '\*\*\*.*too many unknowns' "$WORK/mtl_bad.out"; then
	printf "%-24s -> OK (too many unknowns rejected)\n" "mtl bar size guard"
else
	printf "%-24s -> NG\n" "mtl bar size guard" >&2
	status=1
fi
# (4) SPICE の RL 分枝
sed -e 's/^title = /spice = 1 0 2\ntitle = /' -e 's/^mtl = .*/mtl = 0.1 0 0 1 2/' -e 's/^resistor = .*/port = 2 0 50/' -e 's/^frequency = .*/frequency = 2e6 2e7 1/' "$SRC/mtl_barskin.peec" > "$WORK/bk_sp.peec"
run bk_sp.peec
set -- $(cirsim "$WORK/peec.cir" "$WORK/peec.s2p")
tlok "bar skin spice S" "$1" 8 "$2" 1e-3
# (ch) シールドの伝達インピーダンスを mtl の行列で (mtl_shield.peec の先頭コメント)
cp "$SRC/mtl_shield.peec" "$WORK/"
run mtl_shield.peec
set -- $(mtlnum "$WORK/peec.s2p" | awk '{v[(NR - 1) % 9] = $1} (NR % 9) == 0 {
	# Z21 = 2 S21/((1 - S11)(1 - S22) - S12 S21) (z0 = 1 ohm、列優先)
	ar = 1 - v[1]; ai = -v[2]; br = 1 - v[7]; bi = -v[8];
	dr = (ar * br) - (ai * bi) - (v[3] * v[5]) + (v[4] * v[6]); di = (ar * bi) + (ai * br) - (v[3] * v[6]) - (v[4] * v[5]); m = (dr * dr) + (di * di);
	x = 2 * ((v[3] * dr) + (v[4] * di)) / m; y = 2 * ((v[4] * dr) - (v[3] * di)) / m; w = 8 * atan2(1, 1) * v[0];
	e = sqrt(((x + 0.001) ^ 2) + ((y + (w * 1e-10)) ^ 2)) / sqrt((0.001 ^ 2) + ((w * 1e-10) ^ 2)); if (!(e <= mx)) mx = e; n++
} END {printf "%d %.3e\n", n, mx}')
tlok "mtl shield leakage Zt" "$1" 4 "$2" 1e-3

# 平行な 2 枚の地板 + 遅延 (plates_post.peec の先頭コメント (1) - (5))
cp "$SRC/plates_post.peec" "$WORK/"
run plates_post.peec
cp "$WORK/near.csv" "$WORK/plates_near.csv"
cat > "$WORK/plates.awk" <<'AWK'
# Bessel 関数は積分表示の中点則 / 台形則で求める (コードの級数・漸近展開とは別)
function sinh(x) {return (exp(x) - exp(-x)) / 2}
function bj(n, x,   i, t, s) {s = 0; for (i = 0; i < 400; i++) {t = (i + 0.5) * PI / 400; s += cos((n * t) - (x * sin(t)))} return s / 400}
function by(n, x,   i, t, s, v, u, w) {
	s = 0; for (i = 0; i < 4000; i++) {t = (i + 0.5) * PI / 4000; s += sin((x * sin(t)) - (n * t))} s /= 4000;
	w = 0; for (i = 0; i <= 1100; i++) {v = -6 + (i * 0.01); u = exp(v - exp(-v)); if (u > 30) break; if (x * sinh(u) < 200) w += (exp(n * u) + (((n % 2) ? -1 : 1) * exp(-n * u))) * exp(-x * sinh(u)) * u * (1 + exp(-v))}
	return s - (w * 0.01 / PI)
}
# (ar + j ai) と b (J - jY) の相対誤差
function rel(ar, ai, br, bi,   e) {return sqrt((((ar - br) ^ 2) + ((ai - bi) ^ 2)) / ((br * br) + (bi * bi)))}
function upd(k, e) {if (!(e <= mx[k])) mx[k] = e; nn[k]++}
BEGIN {FS = "[, \t]+"; PI = 4 * atan2(1, 1); C = 299792458; ETA = 4e-7 * PI * C; D = 0.01; A = 1e-4; mx[1] = mx[2] = 0; nn[1] = nn[2] = 0}
FNR == 1 {nf++}
(nf == 1) && ($1 ~ /^[0-9]/) {
	k = 2 * PI * $1 / C; c = k * ETA * D / 4;
	# 対称な 2 ポート : 偶奇モードの Z = 50 (1 + S)/(1 - S)
	for (m = 0; m < 2; m++) {q = m ? -1 : 1; sr = $2 + (q * $4); si = $3 + (q * $5); d = ((1 - sr) ^ 2) + (si * si); zr[m] = 50 * (1 - (sr * sr) - (si * si)) / d; zi[m] = 100 * si / d}
	upd(1, rel((zr[0] + zr[1]) / 2, (zi[0] + zi[1]) / 2, (c * bj(0, k * A)) + (D / (5.8e7 * PI * A * A)), -c * by(0, k * A)));
	upd(1, rel((zr[0] - zr[1]) / 2, (zi[0] - zi[1]) / 2, c * bj(0, k * 0.03), -c * by(0, k * 0.03)));
}
(nf == 2) && ($1 ~ /^[0-9]/) {
	k = 2 * PI * $1 / C; r = sqrt(5) * 0.01; j1 = bj(1, k * r); y1 = by(1, k * r);
	upd(2, rel($9, $10, -k * ETA / 4 * bj(0, k * r), k * ETA / 4 * by(0, k * r)));
	upd(2, rel($11, $12, k / 4 * y1 * 2 / sqrt(5), k / 4 * j1 * 2 / sqrt(5)));
	upd(2, rel($13, $14, -k / 4 * y1 / sqrt(5), -k / 4 * j1 / sqrt(5)));
}
END {printf "%d %.3e %d %.3e\n", nn[1], mx[1], nn[2], mx[2]}
AWK
set -- $(awk -f "$WORK/plates.awk" "$WORK/peec.s2p" "$WORK/plates_near.csv")
tlok "plates post Z (Hankel)" "$1" 10 "$2" 1e-3
tlok "plates post E H" "$3" 15 "$4" 1e-3
printf 'OpenPEEC 1 0\ntitle = short wires between plates\nretardation = 1\ngroundplane = 0\ngroundplane = 0.01\nnode = 1 0 0 0.003\nnode = 2 0.002 0 0.003\nnode = 3 0.001 0.002 0.004\nnode = 4 0.003 0.002 0.004\nresistor = 2 0 1e9\nresistor = 4 0 1e9\nwire = 0 0 0.003 0.002 0 0.003 1e-6 5.8e7 2\nwire = 0.001 0.002 0.004 0.003 0.002 0.004 1e-6 5.8e7 2\nport = 1 2 50\nport = 3 4 50\nfrequency = 1e10 2.5e10 1\nend\n' > "$WORK/plates_h.peec"
run plates_h.peec
set -- $(awk '
	BEGIN {PI = 4 * atan2(1, 1); g[1] = 0.0694318442029737; g[2] = 0.3300094782075719; g[3] = 1 - g[2]; g[4] = 1 - g[1]; w[1] = w[4] = 0.1739274225687269; w[2] = w[3] = 0.3260725774312731; N = 3000; L = 0.002; mx = 0; n = 0}
	$1 ~ /^[0-9]/ {
		k = 2 * PI * $1 / 299792458; mr = mi = 0;
		for (a = 1; a <= 4; a++) for (b = 1; b <= 4; b++) {
			dx = 0.001 + (L * (g[b] - g[a]));
			for (i = -N; i <= N; i++) {
				t = ((i < 0) ? -i : i) / N; t = (t < 0.5) ? 1 : (cos(PI * (t - 0.5)) ^ 2);
				for (q = 1; q >= -1; q -= 2) {r = sqrt((dx * dx) + 4e-6 + ((0.004 - (q * 0.003) - (0.02 * i)) ^ 2)); u = q * t * w[a] * w[b] * L * L / r; mr += u * cos(k * r); mi -= u * sin(k * r)}
			}
		}
		# Z21 = jw 1e-7 (mr + j mi)
		o = 2e-7 * PI * $1; er = -o * mi; ei = o * mr;
		# Z21 = 2 z0 S21/((1 - S11)(1 - S22) - S12 S21)
		ar = 1 - $2; ai = -$3; br = 1 - $8; bi = -$9;
		dr = (ar * br) - (ai * bi) - (($4 * $6) - ($5 * $7)); di = (ar * bi) + (ai * br) - (($4 * $7) + ($5 * $6)); d = (dr * dr) + (di * di);
		zr = 100 * (($4 * dr) + ($5 * di)) / d; zi = 100 * (($5 * dr) - ($4 * di)) / d;
		e = sqrt((((zr - er) ^ 2) + ((zi - ei) ^ 2)) / ((er * er) + (ei * ei))); if (!(e <= mx)) mx = e; n++
	}
	END {printf "%d %.3e\n", n, mx}' "$WORK/peec.s2p")
tlok "plates horizontal Z21" "$1" 2 "$2" 1e-4
# plres <長さ> <分割数> <f1> <f2> : 1/4 波長共振の周波数と、そこでの |R|
plres() {
	printf 'OpenPEEC 1 0\ntitle = open line between plates\ncapacitance = 1\nretardation = 1\ngroundplane = 0\ngroundplane = 0.01\nnode = 1 0 0 0.004\nwire = 0 0 0.004 %s 0 0.004 1e-5 1e30 %d\nport = 1 0 50\nfrequency = %s %s 4\nend\n' "$1" "$2" "$3" "$4" > "$WORK/plates_r.peec"
	run plates_r.peec
	awk -F, '$1 == 1 {if ((n > 0) && (x < 0) && ($4 >= 0)) f0 = f - (x * ($2 - f) / ($4 - x)); f = $2; x = $4; r = ($3 < 0) ? -$3 : $3; if (r > rm) rm = r; n++} END {printf "%.12g %.3e\n", f0, rm}' "$csv"
}
set -- $(plres 0.1 20 7.47e8 7.51e8) $(plres 0.2 40 3.74e8 3.755e8)
chk "plates TEM velocity" "$(awk -v a="$1" -v b="$3" 'BEGIN {printf "%.12g", ((b > 0) && (a > 0)) ? (0.4 / ((1 / b) - (1 / a))) : 0}')" 299792458 1e-3
awk -v a="$2" -v b="$4" 'BEGIN {ok = (a <= 1e-3) && (b <= 1e-3); printf "%-24s |R| at resonance = %s / %s -> %s (<= 1e-3)\n", "plates no radiation", a, b, ok ? "OK" : "NG"; exit ok ? 0 : 1}' || status=1
sed -e 's/ 1e30 40/ 1e30 150/' -e 's/^frequency.*/frequency = 3e8 3e8 0/' "$WORK/plates_r.peec" > "$WORK/plates_d.peec"
run plates_d.peec
plx=$(awk -F, 'NR == 2 {print $4}' "$csv")
sed 's/^title = .*/&\ncompression = 1/' "$WORK/plates_d.peec" > "$WORK/plates_c.peec"
run plates_c.peec
chk "plates compress = dense" "$(awk -F, 'NR == 2 {print $4}' "$csv")" "$plx" 1e-5
# (4) 低周波の遅延あり = 準静的 (L と近傍界)、上の地板の上の接線電界
for r in 0 1; do
	sed -e "s/^title = .*/&\ncapacitance = 1\nretardation = $r\nnearfield = 0.3 0.01 0.005 0.3 0.01 0.025 0 0 1/" -e '/^node = 2/d' -e 's/^port = .*/port = 1 0 50/' -e 's/^frequency.*/frequency = 1e5 1e5 0/' "$SRC/stripline_gp.peec" > "$WORK/plates_s$r.peec"
	run plates_s$r.peec
	getC > "$WORK/plates_s$r.txt"
	cp "$WORK/near.csv" "$WORK/plates_s$r.csv"
done
set -- $(awk -F, 'function ab(x) {return (x < 0) ? -x : x}
	FNR == 1 {nf++; next}
	{for (i = 5; i <= 18; i++) v[nf,FNR,i] = $i}
	END {mx = 0; for (r = 2; r <= 3; r++) for (i = 17; i <= 18; i++) {e = ab((v[1,r,i] / v[2,r,i]) - 1); if (!(e <= mx)) mx = e}
		t = sqrt((v[1,3,5] ^ 2) + (v[1,3,6] ^ 2) + (v[1,3,7] ^ 2) + (v[1,3,8] ^ 2)) / v[1,3,17]; u = sqrt((v[2,3,5] ^ 2) + (v[2,3,6] ^ 2) + (v[2,3,7] ^ 2) + (v[2,3,8] ^ 2)) / v[2,3,17]; printf "%.3e %.3e\n", mx, (t > u) ? t : u}' "$WORK/plates_s0.csv" "$WORK/plates_s1.csv")
tlok "plates low f = static" 4 4 "$1" 1e-4
tlok "plates E tangential = 0" 2 2 "$2" 1e-4

# 斜めの地板 (oblique_gp.peec の先頭コメント (1) - (5))
cp "$SRC/oblique_gp.peec" "$WORK/"
run oblique_gp.peec
set -- $(awk -F, 'NR > 1 {
		if ($3 == 0) {nx = 0; ny = 1} else if ((($2 - $3) ^ 2) < 1e-18) {nx = sqrt(0.5); ny = -nx} else next;
		er = (nx * $5) + (ny * $7); ei = (nx * $6) + (ny * $8);
		t = (($5 - (nx * er)) ^ 2) + (($6 - (nx * ei)) ^ 2) + (($7 - (ny * er)) ^ 2) + (($8 - (ny * ei)) ^ 2) + ($9 ^ 2) + ($10 ^ 2);
		h = (((nx * $11) + (ny * $13)) ^ 2) + (((nx * $12) + (ny * $14)) ^ 2);
		if (!(sqrt(t) <= m * $17)) m = sqrt(t) / $17; if (!(sqrt(h) <= m * $18)) m = sqrt(h) / $18; n++
	} END {printf "%d %.3e\n", n, m}' "$WORK/nearpw.csv")
tlok "oblique gp E tang H norm" "$1" 5 "$2" 1e-6
# (1) 回転。obrot <回転するか> : ダイポール + 直交する 2 枚
obrot() {
	awk -v on="$1" '
		function rot(x, y, z,   a, b, u, v, w) {a = on * 25 * PI / 180; b = on * 40 * PI / 180; u = (x * cos(a)) - (y * sin(a)); v = (x * sin(a)) + (y * cos(a)); X = u; Y = (v * cos(b)) - (z * sin(b)); Z = (v * sin(b)) + (z * cos(b)); return sprintf("%.15g %.15g %.15g", X, Y, Z)}
		BEGIN {
			PI = 4 * atan2(1, 1);
			print "OpenPEEC 1 0\ntitle = rotated corner\ncapacitance = 1\nretardation = 1";
			if (on) printf "groundplane = normal %s 0\ngroundplane = normal %s 0.1\n", rot(1, 0, 0), rot(0, 0, 1); else print "groundplane = x 0\ngroundplane = z 0.1";
			printf "node = 1 %s\nnode = 2 %s\n", rot(0.2, 0, 0.3), rot(0.2, 0.02, 0.3);
			printf "wire = %s ", rot(0.2, -0.23, 0.35); printf "%s 1e-3 5.8e7 6\n", rot(0.2, 0, 0.3); printf "wire = %s ", rot(0.2, 0.02, 0.3); printf "%s 1e-3 5.8e7 6\n", rot(0.2, 0.25, 0.3);
			t = 1.2; q = 0.5; rot(sin(t) * cos(q), sin(t) * sin(q), cos(t)); th = atan2(sqrt((X * X) + (Y * Y)), Z); ph = atan2(Y, X);
			rot(cos(t) * cos(q), cos(t) * sin(q), -sin(t));
			printf "planewave = %.15g %.15g 1 %.15g\n", th * 180 / PI, ph * 180 / PI, (cos(th) * ((X * cos(ph)) + (Y * sin(ph)))) - (Z * sin(th));
			printf "planewave = %.15g %.15g 2 %.15g\n", th * 180 / PI, ph * 180 / PI, (Y * cos(ph)) - (X * sin(ph));
			printf "nearfield = %s ", rot(0.3, 0.1, 0.5); printf "%s 0 0 0\nport = 2 1 50\nfrequency = 3e8 3e8 0\nend\n", rot(0.3, 0.1, 0.5)
		}' > "$WORK/obl_rot.peec"
	run obl_rot.peec
	echo $(awk -F, 'NR == 2 {print $3, $4}' "$csv") $(awk -F, 'NR == 2 {print $3, $4}' "$WORK/pw.csv") $(awk -F, 'NR == 2 {print $17, $18}' "$WORK/near.csv") $(awk -F, 'NR == 2 {print $17, $18}' "$WORK/nearpw.csv")
}
set -- $(obrot 0) $(obrot 1)
set -- $(echo "$@" | awk '{n = NF / 2; for (i = 1; i <= n; i++) {e = ($i / $(i + n)) - 1; if (e < 0) e = -e; if (!(e <= m)) m = e} printf "%d %.3e\n", n, m}')
tlok "oblique gp = rotated" "$1" 8 "$2" 1e-7
# (2) 60 度のくさび (縁 = x 軸)。線は高さ方向 25 度、縁から 10 mm
awk 'BEGIN {PI = 4 * atan2(1, 1); y = 0.01 * cos(25 * PI / 180); z = 0.01 * sin(25 * PI / 180); printf "OpenPEEC 1 0\ntitle = wire in a 60 degree wedge\ncapacitance = 1\ngroundplane = 0\ngroundplane = normal 0 %.15g -0.5 0\nnode = 1 0 %.15g %.15g\nwire = 0 %.15g %.15g 1 %.15g %.15g 1e-5 5.8e7 1\nport = 1 0 50\nfrequency = 1e6 1e6 0\nend\n", sqrt(0.75), y, z, y, z, y, z}' > "$WORK/obl_w.peec"
run obl_w.peec
obc=$(getC)
sed -e 's/^capacitance = 1/capacitance = 0/' -e 's/^wire = .*/&\nresistor = 2 0 1e-9/' "$WORK/obl_w.peec" | awk '/^node = 1/ {print; printf "node = 2 1 %s %s\n", $5, $6; next} {print}' > "$WORK/obl_l.peec"
run obl_l.peec
set -- $(awk 'function g(d,   t) {t = 1 / d; return log(t + sqrt((t * t) + 1)) - sqrt(1 + (1 / (t * t))) + (1 / t)}
	BEGIN {PI = 4 * atan2(1, 1); a0 = 25 * PI / 180; s = g(1e-5); for (k = 0; k < 3; k++) {if (k) s += g(0.02 * sin(k * PI / 3)); s -= g(0.02 * sin((((2 * k * PI / 3) - (2 * a0)) / 2 < 0) ? ((2 * a0) - (2 * k * PI / 3)) / 2 : ((2 * k * PI / 3) - (2 * a0)) / 2))} printf "%.12g %.12g\n", 2e-7 * s, 1 / (299792458 ^ 2 * 2e-7 * s)}')
chk "wedge 60 L (5 images)" "$(getL)" "$1" 2e-5
chk "wedge 60 C (5 images)" "$obc" "$2" 2e-5
# (4) 全放射電力 = 入力電力 (損失の無い導体)
sed -e 's/ 5.8e7 8$/ 1e12 8/' -e '/^planewave/d' -e '/^nearfield/d' -e 's/^frequency/farfield = 36 48\n&/' "$SRC/oblique_gp.peec" > "$WORK/obl_f.peec"
run obl_f.peec
chk "wedge 45 efficiency" "$(sed -n 's/^farfield :.*eff = \([0-9.eE+-]*\).*/\1/p' "$log" | tail -1)" 1 0.005
gpbad=0
for ed in 's/normal 1 -1 0 0/normal 1 -2 0 0/' 's/normal 1 -1 0 0/normal 0 -1 0 -1/' 's/normal 1 -1 0 0/normal 0 0 0 0/' 's/normal 1 -1 0 0/normal 1 -1 0/' 's/normal 1 -1 0 0/normal 1 -1 0 0.5/' 's/^groundplane = normal 1 .*/&\ngroundplane = normal -1 0 0 -1/' 's/normal 0 1 0 0/normal 1 1.7320508075688772 0 0/'; do
	sed "$ed" "$SRC/oblique_gp.peec" > "$WORK/gp_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 gp_bad.peec > gp_bad.out 2>&1) && gpbad=1
	grep -q '\*\*\*.*ground' "$WORK/gp_bad.out" || gpbad=1
done
if [ "$gpbad" = 0 ]; then
	printf "%-24s -> OK (7/7 unusable planes rejected)\n" "oblique gp guard"
else
	printf "%-24s -> NG\n" "oblique gp guard" >&2
	status=1
fi

echo "--- curved dielectric surfaces (dball / drod)"
# dbz <ファイル> : 解いて Re Im を出す
dbz() {
	run "$1"
	awk -F, '$1 + 0 > 0 {print $3, $4; exit}' "$WORK/zin.csv"
}
db='s/^dball = .*//'
dbo='s/ 0\.3 0 -0\.05/ 1.6 0 -0.05/g; s/ 0\.3 0 0\.05/ 1.6 0 0.05/g; s/ -0\.2 0\.4 0\.1/ -0.2 1.4 0.1/g; s/ -0\.1 0\.4 0\.1/ -0.1 1.4 0.1/g'
cp "$SRC/dball.peec" "$WORK/"
{
	k=0
	# 中 / 外 / 中 (tanδ = 0.1)。それぞれ 誘電体なし、分割 3、分割 6
	for c in ' 4' ' 4 ' ' 4 0.1'; do
		k=$((k + 1))
		mv=''; if [ $k = 2 ]; then mv="$dbo"; fi
		for n in 0 3 6; do
			sed -e "$mv" -e "s/^dball = .*/$([ $n = 0 ] || echo "dball = 0 0 0 1 $n$c")/" "$SRC/dball.peec" > "$WORK/db_1.peec"
			echo "$k $n $(dbz db_1.peec)"
		done
	done
} > "$WORK/db_ser.txt"
set -- $(awk '
	function legendre(c, n,   k) {pl[0] = 1; pl[1] = c; for (k = 2; k <= n; k++) pl[k] = (((2 * k - 1) * c * pl[k - 1]) - ((k - 1) * pl[k - 2])) / k}
	# 線 i と線 j の ΔP (4 点 Gauss)。ε = er - j ei。結果は sr, si に w を掛けて足す
	function add(k, i, j, w,   a, b, m, n, r1, r2, c, u, v, t, dr, di, ur, ui, nr, ni, q) {
		for (a = 1; a <= 4; a++) for (b = 1; b <= 4; b++) {
			r1 = r2 = c = 0;
			for (m = 1; m <= 3; m++) {u = x[k,i,m] + (gx[a] * d[i,m]); v = x[k,j,m] + (gx[b] * d[j,m]); r1 += u * u; r2 += v * v; c += u * v}
			r1 = sqrt(r1); r2 = sqrt(r2); legendre(c / (r1 * r2), 60);
			for (n = 0; n <= 60; n++) {
				dr = (er * n) + n + 1; di = -ei * n;
				if (k == 2) {t = -n / ((r1 * r2) ^ (n + 1)); ur = er - 1; ui = -ei}
				else {
					t = (n + 1) * ((r1 * r2) ^ n);                      # (ε-1)/ε
					q = (er * er) + (ei * ei); ur = 1 - (er / q); ui = -ei / q
				}
				q = (dr * dr) + (di * di); nr = ((ur * dr) + (ui * di)) / q; ni = ((ui * dr) - (ur * di)) / q;
				sr += w * gw[a] * gw[b] * t * pl[n] * nr * K; si += w * gw[a] * gw[b] * t * pl[n] * ni * K
			}
		}
	}
	{re[$1,$2] = $3; im[$1,$2] = $4; nn++}
	END {
		PI = 4 * atan2(1, 1); K = 1 / (4 * PI * 8.8541878128e-12); w = 2 * PI * 1e3;
		split("-0.8611363115940526 -0.3399810435848563 0.3399810435848563 0.8611363115940526", gx, " ");
		split("0.1739274225687269 0.3260725774312731 0.3260725774312731 0.1739274225687269", gw, " ");
		for (k = 1; k <= 3; k++) {
			x[k,1,1] = (k == 2) ? 1.6 : 0.3; x[k,1,2] = 0; x[k,1,3] = 0; x[k,2,1] = -0.15; x[k,2,2] = (k == 2) ? 1.4 : 0.4; x[k,2,3] = 0.1
		}
		d[1,1] = 0; d[1,2] = 0; d[1,3] = 0.05; d[2,1] = 0.05; d[2,2] = 0; d[2,3] = 0;
		for (k = 1; k <= 3; k++) {
			er = 4; ei = (k == 3) ? 0.4 : 0; sr = si = 0;
			add(k, 1, 1, 1); add(k, 2, 2, 1); add(k, 1, 2, -2);
			# Z = P/(jω) なので P = jω Z。分割 3 と 6 から補外し、誘電体なしの寄与 (中なら 1/ε 倍) を引く
			pr = -w * ((4 * im[k,6]) - im[k,3]) / 3; pi = w * ((4 * re[k,6]) - re[k,3]) / 3;
			fr = -w * im[k,0]; fi = w * re[k,0]; q = (er * er) + (ei * ei);
			if (k != 2) {t = ((fr * er) - (fi * ei)) / q; fi = ((fi * er) + (fr * ei)) / q; fr = t}
			e = sqrt((((pr - fr - sr) ^ 2) + ((pi - fi - si) ^ 2)) / ((sr * sr) + (si * si)));
			printf "%d %.3e ", nn, e
		}
		print ""
	}' "$WORK/db_ser.txt")
tlok "dball inside (series)" "$1" 9 "$2" 5e-4
tlok "dball outside (series)" "$3" 9 "$4" 2e-3
tlok "dball loss (series)" "$5" 9 "$6" 5e-4
# (3) 入れ子 : 半径 0.6 の芯 (Debye、f = 緩和周波数で ε = 6 - 3j) + ε = 3 の殻。中心の線の長さ 0.04
sed -e 's/^node = 1 .*/node = 1 0 0 -0.02/; s/^node = 2 .*/node = 2 0 0 0.02/; /^node = [34]/d' -e 's/^wire = 0\.3 .*/wire = 0 0 -0.02 0 0 0.02 1e-5 5.8e7 2/; /^wire = -/d' -e 's/^port = .*/port = 1 0 50/' "$SRC/dball.peec" > "$WORK/db_c.peec"
sed "$db" "$WORK/db_c.peec" > "$WORK/db_c0.peec"
sed 's/^dball = .*/dball = 0 0 0 1 4 3\ndball = 0 0 0 0.6 4 9 0 3 1e3/' "$WORK/db_c.peec" > "$WORK/db_c1.peec"
set -- $(echo "$(dbz db_c0.peec) $(dbz db_c1.peec)" | awk '{
		PI = 4 * atan2(1, 1); K = 1 / (4 * PI * 8.8541878128e-12); w = 2 * PI * 1e3; q = 36 + 9;
		# 1/ε = (6 + 3j)/45。P = P0/ε + K ((1/3 - 1/ε)/0.6 + (1 - 1/3)/1)
		p0 = -w * $2; pr = (p0 * 6 / q) + (K * (((1 / 3) - (6 / q)) / 0.6 + (2 / 3))); pi = (p0 * 3 / q) - (K * (3 / q) / 0.6);
		# 線の損失 (導体) は無視できる
		e = sqrt((((-w * $4) - pr) ^ 2 + ((w * $3) - pi) ^ 2) / ((pr * pr) + (pi * pi))); printf "%d %.3e\n", NF, e
	}')
tlok "dball nested (exact)" "$1" 4 "$2" 1e-5
# (4) 地板 = 鏡映 (線と鏡像の線の間は 2 倍)
sed -e 's/^node = 1 .*/node = 1 0.5 0 1.2/; s/^node = 2 .*/node = 2 0.7 0.1 1.3/; /^node = [34]/d' -e 's/^wire = 0\.3 .*/wire = 0.5 0 1.2 0.7 0.1 1.3 1e-5 5.8e7 2/; /^wire = -/d' -e 's/^port = .*/port = 1 0 50/' -e 's/^dball = .*/dball = 0 0 1.1 1 4 5\ngroundplane = 0/' "$SRC/dball.peec" > "$WORK/db_g.peec"
sed -e 's/^node = 1 .*/&\nnode = 3 0.5 0 -1.2\nnode = 4 0.7 0.1 -1.3/' -e 's/^wire = .*/&\nwire = 0.5 0 -1.2 0.7 0.1 -1.3 1e-5 5.8e7 2/' -e 's/^port = .*/port = 1 3 50/' -e 's/^groundplane = .*/dball = 0 0 -1.1 1 4 5/' "$WORK/db_g.peec" > "$WORK/db_m.peec"
set -- $(echo "$(dbz db_g.peec) $(dbz db_m.peec)" | awk '{e = (2 * $2 / $4) - 1; if (e < 0) e = -e; printf "%d %.3e\n", NF, e}')
tlok "dball over gp = mirror" "$1" 4 "$2" 1e-6
# (5) 同軸に入れた棒と筒
{
	for c in '' 'drod = 0 0 0 0 0 L 0.6 0 N 12 3 10' 'drod = 0 0 0 0 0 L 0.8 0.4 N 12 2 10'; do
		for x in 3 5; do
			{
				printf 'OpenPEEC 1 0\ntitle = coax\ncapacitance = 1\nnode = 1 0 0 0\nnode = 3 1 0 0\nwire = 0 0 0 0 0 %s 0.1 5.8e7 %d\n' $x $((2 * x))
				printf 'tube = 0 0 0 0 0 %s 1 0 0 1e-4 5.8e7 12 %d\n' $x $((2 * x))
				echo "$c" | sed "s/ L / $x /; s/ N / $((2 * x)) /"
				printf 'port = 1 3 50\nfrequency = 1 1 0\nend\n'
			} > "$WORK/db_x.peec"
			dbz db_x.peec
		done
	done
} > "$WORK/db_cx.txt"
set -- $(awk '{c[NR] = -1 / (8 * atan2(1, 1) * $2)} END {
		k = 2 * 4 * atan2(1, 1) * 8.8541878128e-12; c0 = (c[2] - c[1]) / 2; a = k / c0;       # ln(外半径/0.1) を空気の値から
		e1 = ((c[4] - c[3]) / 2 * ((log(6) / 10) + (a - log(6))) / k) - 1; e2 = ((c[6] - c[5]) / 2 * ((log(2) / 10) + (a - log(2))) / k) - 1;
		a = (a / log(10)) - 1; if (a < 0) a = -a; if (e1 < 0) e1 = -e1; if (e2 < 0) e2 = -e2;
		printf "%d %.3e %.3e\n", NR * (a < 0.02), e1, e2
	}' "$WORK/db_cx.txt")
tlok "drod in coax (exact)" "$1" 6 "$2" 2e-3
tlok "drod tube in coax" "$1" 6 "$3" 2e-3
# (6) 場。中心の短い線に 1 A を入れた入れ子の球の E = q/(4πε0 ε r²) (ガウスの法則、殻と外で)
sed -e 's/^node = 1 .*/node = 1 0 0 -0.02/; s/^node = 2 .*/node = 2 0 0 0.02/; /^node = [34]/d' -e 's/^wire = 0\.3 .*/wire = 0 0 -0.02 0 0 0.02 1e-5 5.8e7 2/; /^wire = -/d' -e 's/^port = .*/port = 1 0 50/' \
	-e 's/^dball = .*/dball = 0 0 0 1 6 2\ndball = 0 0 0 0.5 6 5\nnearfield = 0.75 0 0 2.75 0 0 4 0 0/' "$SRC/dball.peec" > "$WORK/db_n.peec"
run db_n.peec
set -- $(awk -F, '$1 + 0 > 0 {
		PI = 4 * atan2(1, 1); r = $2; q = 1 / (2 * PI * $1); x = q / (4 * PI * 8.8541878128e-12 * ((r < 1) ? 2 : 1) * r * r);      # q = 1/jω
		e = sqrt(($5 ^ 2) + (($6 + x) ^ 2)) / x; if (!(e <= m)) m = e; n++
	} END {printf "%d %.3e\n", n, m}' "$WORK/near.csv")
tlok "dball near E (Gauss)" "$1" 5 "$2" 2e-3
# 平面波 (準静的) : 球の中は 3/(ε+2) 倍の一様な電界、外は双極子。短いダイポールの開放端電圧と放射は 3/(ε+2) 倍、散乱界は k²(ε-1)/(ε+2)
for c in 0 1; do
	{
		printf 'OpenPEEC 1 0\ntitle = sphere in a plane wave\ncapacitance = 1\nnode = 1 0 0 -1e-6\nnode = 2 0 0 1e-6\nwire = 0 0 -0.05 0 0 -1e-6 1e-5 5.8e7 8\nwire = 0 0 1e-6 0 0 0.05 1e-5 5.8e7 8\n'
		if [ $c = 1 ]; then echo 'dball = 0 0 0 1 8 4 0.5'; fi
		printf 'port = 2 1 50\nplanewave = 90 0 1 1\nnearfield = 0.5 0 0.3 0.5 0 1.8 0 0 5\nfarfield = 18 8\nfrequency = 1e5 1e5 0\nend\n'
	} > "$WORK/db_w$c.peec"
	run db_w$c.peec
	{
		awk -F, '$1 + 0 > 0 {print "v", $3, $4}' "$WORK/pw.csv"
		awk -F, '$1 + 0 > 0 && $2 + 0 == 90 && $3 + 0 == 0 {print "f", $4, $5}' "$WORK/far.csv"
		awk -F, '$1 + 0 > 0 && $2 + 0 == 90 && $3 + 0 == 0 {print "s", $4, $5}' "$WORK/farpw.csv"
		awk -F, '$1 + 0 > 0 {print "n", $2, $4, $5, $6, $9, $10}' "$WORK/nearpw.csv"
	} > "$WORK/db_w$c.txt"
done
set -- $(awk '
	function err(a, b, c, d) {return sqrt((((a - c) ^ 2) + ((b - d) ^ 2)) / ((c * c) + (d * d)))}
	FNR == NR {if ($1 != "n") {r0[$1] = $2; i0[$1] = $3}; next}
	FNR == 1 {
		# g = 3/(ε+2)、a = (ε-1)/(ε+2)、ε = 4 - 2j
		er = 4; ei = -2; q = ((er + 2) ^ 2) + (ei * ei); gr = 3 * (er + 2) / q; gi = -3 * ei / q; ar = 1 - gr; ai = -gi
	}
	$1 == "v" {ev = err($2, $3, (r0["v"] * gr) - (i0["v"] * gi), (r0["v"] * gi) + (i0["v"] * gr)); n++}
	$1 == "f" {ef = err($2, $3, (r0["f"] * gr) - (i0["f"] * gi), (r0["f"] * gi) + (i0["f"] * gr)); n++}
	$1 == "s" {k = 8 * atan2(1, 1) * 1e5 / 299792458; es = err($2, $3, k * k * ar, k * k * ai); n++}
	$1 == "n" {
		# θ 偏波 (θ = 90 度) は -z 向き。外は一様な界 + 双極子
		r = sqrt(($2 ^ 2) + ($3 ^ 2)); n++;
		if (r < 1) {xr = xi = 0; zr = -gr; zi = -gi}
		else if (r > 1.2) {u = -3 * $2 * $3 / (r ^ 5); v = -((3 * $3 * $3 / (r ^ 5)) - (1 / (r ^ 3))); xr = u * ar; xi = u * ai; zr = (v * ar) - 1; zi = v * ai}
		else next;
		e = sqrt((($4 - xr) ^ 2) + (($5 - xi) ^ 2) + (($6 - zr) ^ 2) + (($7 - zi) ^ 2)); if (!(e <= en)) en = e
	}
	END {printf "%d %.3e %.3e %.3e %.3e\n", n, en, ev, ef, es}' "$WORK/db_w0.txt" "$WORK/db_w1.txt")
tlok "dball in plane wave E" "$1" 9 "$2" 5e-3
tlok "dball Voc 3/(e+2)" "$1" 9 "$3" 5e-3
tlok "dball far field 3/(e+2)" "$1" 9 "$4" 1e-2
tlok "dball Rayleigh scatter" "$1" 9 "$5" 5e-3
# 地板の上の球 : 面上の接線電界 = 0 (送信と平面波の全界)
sed -e 's/^groundplane = .*/&\nplanewave = 40 30 1 1\nnearfield = -1 0.2 0 1 0.2 0 4 0 0\nnearfield = 0.3 0.2 0.05 0.3 0.2 0.05 0 0 0/' -e 's/^frequency = .*/frequency = 1e6 1e6 0/' "$WORK/db_g.peec" > "$WORK/db_gn.peec"
run db_gn.peec
set -- $(awk -F, '$1 + 0 > 0 {n++; e = sqrt((($5 ^ 2) + ($6 ^ 2) + ($7 ^ 2) + ($8 ^ 2)) / (($9 ^ 2) + ($10 ^ 2))); if ($4 == 0) {if (!(e <= m)) m = e} else if (!(e > 1e-4)) m = 1} END {printf "%d %.3e\n", n, m}' "$WORK/near.csv" "$WORK/nearpw.csv")
tlok "dball gp E tang = 0" "$1" 12 "$2" 1e-10
# 地板の上の電界 = 鏡映の構造を置いた空間の電界
for c in g m; do
	sed 's/^port = .*/&\nnearfield = -1.5 0.3 0.4 1.5 0.3 2.6 3 0 2/' "$WORK/db_$c.peec" > "$WORK/db_e$c.peec"
	run db_e$c.peec
	cp "$WORK/near.csv" "$WORK/db_e$c.csv"
done
set -- $(awk -F, 'FNR == NR {for (i = 5; i <= 10; i++) v[FNR, i] = $i; next}
	$1 + 0 > 0 {n++; a = b = 0; for (i = 5; i <= 10; i++) {a += ($i - v[FNR, i]) ^ 2; b += $i ^ 2}; e = sqrt(a / b); if (!(e <= m)) m = e}
	END {printf "%d %.3e\n", n, m}' "$WORK/db_eg.csv" "$WORK/db_em.csv")
tlok "dball gp near = mirror" "$1" 12 "$2" 1e-6
# 球の脇に浮いた線 : 線の正味の電荷は 0 なので、散乱界は遠くで 1/r³ (電荷が残ると 1/r²)。z 軸上は入射界の位相が 0
printf 'OpenPEEC 1 0\ntitle = floating wire\ncapacitance = 1\nnode = 1 0 0 1.2\nwire = 0 0 1.2 0 0 2.2 1e-3 5.8e7 8\nport = 1 0 50\ndball = 0 0 0 1 4 4\nplanewave = 90 0 1 1\nnearfield = 0 0 -100 0 0 100 0 0 1\nnearfield = 0 0 -200 0 0 200 0 0 1\nfrequency = 1e3 1e3 0\nend\n' > "$WORK/db_f.peec"
run db_f.peec
set -- $(awk -F, '$1 + 0 > 0 {n++; e[n] = $9 + 1} END {d = (e[2] - e[1]) / (e[2] + e[1]); if (d < 0) d = -d; r = (e[1] + e[2]) / (e[3] + e[4]) / 8 - 1; if (r < 0) r = -r; printf "%d %.3e\n", n, (d > r) ? d : r}' "$WORK/nearpw.csv")
tlok "dball floating wire q = 0" "$1" 4 "$2" 5e-2
# 損失が無ければ束縛電荷を消去した C は実数なので、SPICE にもそのまま書ける
sed -e 's/^capacitance = 1/&\nspice = 1/' -e 's/^frequency = .*/frequency = 1e4 1e5 1/' -e 's/ 50$/ 1e6/' "$SRC/dball.peec" > "$WORK/db_sp.peec"
run db_sp.peec
# cirsim は相互誘導 (K) を読まないので、インダクタンスが効かない周波数で容量だけを確かめる
grep -v '^K' "$WORK/peec.cir" > "$WORK/db_sp.cir"
set -- $(cirsim "$WORK/db_sp.cir" "$WORK/peec.s1p")
tlok "dball spice S" "$1" 2 "$2" 1e-6
# (7) 電荷を未知数にする経路 (圧縮 / basis = 1) と密行列が、送信・平面波の両方で一致 (Debye 分散の球 + 埋め込みの芯)。
#     basis = 1 との差は離散化 (線の分割 8 / 16 / 32 で 0.55 / 0.16 / 0.05 %)
for c in 0 compression basis; do
	printf 'OpenPEEC 1 0\ntitle = wires on a ball\ncapacitance = 1\n%s\nnode = 1 0 0 0.6\nnode = 2 0 0.3 0.6\nwire = 0 0 0.6 0 0 1.6 1e-3 5.8e7 32\nwire = 0 0.3 0.6 0 0.3 1.6 1e-3 5.8e7 32\ndball = 0 0 0 1 4 4 0 2 3e5 2\ndball = 0 0 0 0.5 3 2\nport = 1 2 50\nplanewave = 60 20 1 1\nnearfield = 1.5 0 0 2.5 0 0 2 0 0\nfrequency = 1e5 1e6 1\nend\n' "$([ $c = 0 ] || echo "$c = 1")" > "$WORK/db_q.peec"
	run db_q.peec
	awk -F, '$1 + 0 > 0 {if (FILENAME ~ /zin/) print $3, $4; else if (FILENAME ~ /pw.csv$/ && FILENAME !~ /near/) print $3, $4; else for (i = 5; i <= 10; i++) print $i, 0}' "$WORK/zin.csv" "$WORK/pw.csv" "$WORK/near.csv" "$WORK/nearpw.csv" > "$WORK/db_q$c.txt"
done
for c in compression basis; do
	# 行の並び : Zin 2 行、平面波の電圧 2 行、近傍界 (送信 / 平面波) 36 行ずつ
	set -- $(awk 'FNR == NR {x[FNR] = $1; y[FNR] = $2; next}
		{g = (FNR <= 2) ? 1 : (FNR <= 4) ? 2 : (FNR <= 40) ? 3 : 4; a[g] += (($1 - x[FNR]) ^ 2) + (($2 - y[FNR]) ^ 2); b[g] += (x[FNR] ^ 2) + (y[FNR] ^ 2); n++}
		END {for (g = 1; g <= 4; g++) {e = sqrt(a[g] / b[g]); if (!(e <= m)) m = e}; printf "%d %.3e\n", n, m}' "$WORK/db_q0.txt" "$WORK/db_q$c.txt")
	tlok "dball $c = dense" "$1" 76 "$2" "$([ $c = basis ] && echo 1e-3 || echo 1e-6)"
done
# (8) ブリックの立方体と球 : 1 個ずつの分極率 b、q から、軸方向に並べた 2 つの双極子の結合 (c = 2/d³) の式
for c in b q t; do
	{
		printf 'OpenPEEC 1 0\ntitle = brick and ball\ncapacitance = 1\nnode = 1 30 0 0\nwire = 30 0 0 30 0 0.01 1e-5 5.8e7 1\nport = 1 0 50\n'
		if [ $c != q ]; then echo 'dielectric = -0.8 -0.8 3.2 1.6 0 0 0 1.6 0 1.6 4 4 4 4'; fi
		if [ $c != b ]; then echo 'dball = 0 0 0 1 6 4'; fi
		printf 'planewave = 90 0 1 1\nfarfield = 2 4\nfrequency = 1e5 1e5 0\nend\n'
	} > "$WORK/db_b$c.peec"
	run db_b$c.peec
	awk -F, -v c=$c '$1 + 0 > 0 && $2 + 0 == 90 && $3 + 0 == 0 {print c, $4 / ((8 * atan2(1, 1) * 1e5 / 299792458) ^ 2)}' "$WORK/farpw.csv"
done > "$WORK/db_b.txt"
set -- $(awk '{v[$1] = $2; n++} END {s = v["b"] + v["q"]; u = v["b"] * v["q"]; c = 2 / 64; e = (v["t"] - s) / (((s + (2 * c * u)) / (1 - (c * c * u))) - s) - 1; if (e < 0) e = -e; printf "%d %.3e\n", n, e}' "$WORK/db_b.txt")
tlok "dball + brick coupling" "$1" 3 "$2" 5e-2
# (9) 平行な地板の間 : 両面で接線電界 0、上の面を遠ざけると 1 枚の地板の値
for c in 1 40 0; do
	{
		printf 'OpenPEEC 1 0\ntitle = ball between planes\ncapacitance = 1\ngroundplane = 0\n'
		if [ $c != 0 ]; then echo "groundplane = $c"; fi
		printf 'node = 1 -0.3 0 0.85\nwire = -0.3 0 0.85 0.3 0 0.85 1e-3 5.8e7 6\ndball = 0 0 0.45 0.3 2 6\nport = 1 0 50\nnearfield = 0.1 0.2 0 0.1 0.2 1 0 0 1\nfrequency = 1e5 1e5 0\nend\n'
	} > "$WORK/db_p.peec"
	run db_p.peec
	awk -F, -v c=$c '$1 + 0 > 0 {print "z" c, $4}' "$csv"
	if [ $c = 1 ]; then awk -F, '$1 + 0 > 0 {print "e", sqrt((($5 ^ 2) + ($6 ^ 2) + ($7 ^ 2) + ($8 ^ 2)) / (($9 ^ 2) + ($10 ^ 2)))}' "$WORK/near.csv"; fi
done > "$WORK/db_p.txt"
set -- $(awk '{n++} $1 == "e" {if (!($2 <= m)) m = $2; next} {z[$1] = $2} END {e = (z["z40"] / z["z0"]) - 1; if (e < 0) e = -e; if (!(e <= m)) m = e; if (!(z["z1"] / z["z0"] < 0.95)) m = 1; printf "%d %.3e\n", n, m}' "$WORK/db_p.txt")
tlok "dball parallel planes" "$1" 5 "$2" 5e-6
# (10) 面の上・ごく狭いすき間・入れ子。dbq <ファイル> : 解いて Im Zin を出す (拒否や時間切れは 0)。CPU 時間は 30 秒まで
dbq() {
	rm -f "$csv" "$log"
	(ulimit -t 30 2> /dev/null || true; run "$1") > /dev/null 2>&1 || true
	awk -F, '$1 + 0 > 0 {print $4; n = 1; exit} END {if (!n) print 0}' "$csv" 2> /dev/null || echo 0
}
# 円柱の両端面にちょうど載せた円板の電極 = 円柱を両側 1e-6 縮めた極限。z 軸と斜めの軸 (向きと原点を変えても同じ値)
for c in '0 0 0 0 0 1' '1.3 -2.1 0.7 0.36 0.48 0.8' '-0.4 0.9 2.2 0.6627417 -0.5522847 0.5057527'; do
	for g in 0 1e-6; do
		echo "$c $g" | awk '{
			l = sqrt(($4 ^ 2) + ($5 ^ 2) + ($6 ^ 2)); for (i = 1; i <= 3; i++) {c[i] = $i; n[i] = $(3 + i) / l}
			a = sprintf("%.10g %.10g %.10g", c[1], c[2], c[3]); b = sprintf("%.10g %.10g %.10g", c[1] + (0.2 * n[1]), c[2] + (0.2 * n[2]), c[3] + (0.2 * n[3]));
			printf "OpenPEEC 1 0\ntitle = flush electrodes\ncapacitance = 1\nnode = 1 %s\nnode = 2 %s\n", a, b;
			printf "disk = %s %.12g %.12g %.12g 0.5 1e-3 5.8e7 2 8\ndisk = %s %.12g %.12g %.12g 0.5 1e-3 5.8e7 2 8\n", a, n[1], n[2], n[3], b, n[1], n[2], n[3];
			u = $7; v = 0.2 - $7;
			printf "drod = %.10g %.10g %.10g %.10g %.10g %.10g 0.5 0 3 8 2 4\n", c[1] + (u * n[1]), c[2] + (u * n[2]), c[3] + (u * n[3]), c[1] + (v * n[1]), c[2] + (v * n[2]), c[3] + (v * n[3]);
			printf "port = 1 2 50\nfrequency = 1e4 1e4 0\nend\n"
		}' > "$WORK/db_e.peec"
		dbq db_e.peec
	done
done > "$WORK/db_e.txt"
set -- $(awk 'BEGIN {m = 0} {x[NR] = $1} END {for (k = 1; k <= 5; k += 2) {e = (x[k] == 0) ? 1 : ((x[k] / x[2]) - 1); if (e < 0) e = -e; if (!(e <= m)) m = e; e = (x[k + 1] / x[2]) - 1; if (e < 0) e = -e; if (!(e <= m)) m = e} printf "%d %.3e\n", NR, m}' "$WORK/db_e.txt")
tlok "drod flush electrodes" "$1" 6 "$2" 1e-4
# 4 角柱の側面・稜線にちょうど載せた線 (z 軸の棒の頂点は -y から始まる)、球面の上の線 : 遠くの電界は 1 A の電荷 q = 1/jω だけで決まる (±z の平均で双極子を消す)
for c in '0.15 -0.55 0.5 0.55 -0.15 0.5;drod = 0 0 0 0 0 1 0.55862844 0 4 4 3 6' '0 -0.7 0.2 0 -0.7 0.8;drod = 0 0 0 0 0 1 0.55862844 0 4 4 3 6' '-0.05 0 1 0.05 0 1;dball = 0 0 0 1 2 6'; do
	a=${c%%;*}
	{
		printf 'OpenPEEC 1 0\ntitle = wire on a surface\ncapacitance = 1\nnode = 1 %s\n' "$(echo "$a" | cut -d' ' -f1-3)"
		echo "wire = $a 1e-3 5.8e7 4"
		echo "${c#*;}"
		printf 'port = 1 0 50\nnearfield = 0 0 -100 0 0 100 0 0 1\nfrequency = 1e4 1e4 0\nend\n'
	} > "$WORK/db_s.peec"
	dbq db_s.peec > /dev/null
	awk -F, '$1 + 0 > 0 {print (($4 > 0) ? 1 : -1) * $10}' "$WORK/near.csv"
done > "$WORK/db_s.txt"
set -- $(awk 'BEGIN {m = 0} {x[NR] = $1} END {
		q = 1 / (8 * atan2(1, 1) * 1e4 * 4 * 4 * atan2(1, 1) * 8.8541878128e-12 * 1e4);
		for (k = 1; k <= NR; k += 2) {e = (-(x[k] + x[k + 1]) / (2 * q)) - 1; if (e < 0) e = -e; if (!(e <= m)) m = e}
		printf "%d %.3e\n", NR, m
	}' "$WORK/db_s.txt")
tlok "drod surface wire (Gauss)" "$1" 6 "$2" 2e-3
# 地板に立てた円柱 (底面が地板の上) = 鏡映の構造を置いた空間 (遠方界。物体の双極子は中心に置くので、中心の高さによらない水平方向で比べる)
for c in g m; do
	{
		printf 'OpenPEEC 1 0\ntitle = rod on a plane\ncapacitance = 1\nnode = 1 0.7 0 0.1\nwire = 0.7 0 0.1 0.7 0 0.5 1e-2 5.8e7 4\n'
		if [ $c = g ]; then printf 'port = 1 0 50\ngroundplane = 0\ndrod = 0 0 0 0 0 0.5 0.5 0 4 12 3 6\n'
		else printf 'node = 2 0.7 0 -0.1\nwire = 0.7 0 -0.1 0.7 0 -0.5 1e-2 5.8e7 4\nport = 1 2 50\ndrod = 0 0 -0.5 0 0 0.5 0.5 0 8 12 3 6\n'; fi
		printf 'farfield = 6 8\nfrequency = 1e6 1e6 0\nend\n'
	} > "$WORK/db_t.peec"
	dbq db_t.peec > /dev/null
	awk -F, '$1 + 0 > 0 && $2 + 0 == 90 {print $4, $5, $6, $7}' "$WORK/far.csv"
done > "$WORK/db_t.txt"
set -- $(awk 'BEGIN {a = b = 0} {for (i = 1; i <= 4; i++) v[NR, i] = $i} END {
		h = NR / 2; for (k = 1; k <= h; k++) for (i = 1; i <= 4; i++) {a += (v[k, i] - v[k + h, i]) ^ 2; b += v[k + h, i] ^ 2}
		printf "%d %.3e\n", NR, (b > 0) ? sqrt(a / b) : 1
	}' "$WORK/db_t.txt")
tlok "drod on gp far = mirror" "$1" 16 "$2" 1e-6
# 薄い被覆の極限 (厚さ 1e-9) = 芯だけの球 (Zin と遠方界)。すき間 1e-8 の筒 + 芯 = 1 本の棒。書く順にもよらない
{
	for c in 'dball = 0 0 0 1 2 10' 'dball = 0 0 0 1 2 2\ndball = 0 0 0 0.999999999 2 10' 'dball = 0 0 0 0.999999999 2 10\ndball = 0 0 0 1 2 2' \
	         'drod = 0 0 -1 0 0 1 1 0 4 12 4 5' 'drod = 0 0 -1 0 0 1 1 0.5 4 12 2 5\ndrod = 0 0 -1 0 0 1 0.49999999 0 4 12 2 5'; do
		printf "OpenPEEC 1 0\ntitle = thin coat\ncapacitance = 1\nnode = 1 1.15 0 -0.2\nnode = 2 1.15 0 0.2\nwire = 1.15 0 -0.2 1.15 0 -0.5 1e-3 5.8e7 4\nwire = 1.15 0 0.2 1.15 0 0.5 1e-3 5.8e7 4\nport = 1 2 50\n$c\nfarfield = 4 8\nfrequency = 1e4 1e4 0\nend\n" > "$WORK/db_k.peec"
		rm -f "$WORK/far.csv"
		echo "$(dbq db_k.peec) $(awk -F, '$1 + 0 > 0 && $2 + 0 == 90 && $3 + 0 == 0 {print $5; n = 1} END {if (!n) print 0}' "$WORK/far.csv" 2> /dev/null || echo 0)"
	done
} > "$WORK/db_k.txt"
set -- $(awk 'BEGIN {m = 0} {x[NR] = $1; y[NR] = $2} END {
		for (k = 2; k <= 5; k++) {
			if (k == 4) continue;
			r = (k < 4) ? 1 : 4; e = (x[r] == 0 || y[r] == 0) ? 1 : ((x[k] / x[r]) - 1); if (e < 0) e = -e; if (!(e <= m)) m = e;
			e = (y[r] == 0) ? 1 : ((y[k] / y[r]) - 1); if (e < 0) e = -e; if (!(e <= m)) m = e
		}
		printf "%d %.3e\n", NR, m
	}' "$WORK/db_k.txt")
tlok "dball thin coat = core" "$1" 5 "$2" 1e-6
# 位置関係は分割によらず元の形で決まる。拒否 : 重複、交差する棒 (分割 1 と 4)、球の重なり 0.02、端面の接触、交差した輪、
# 球に埋まったブリックの角・稜線、筒の穴の壁に食い込むブリック、分割した多面体の交差。受理 : 突き合わせのすき間 1e-9、鎖の輪、穴を通る棒、穴に内接するブリック
dbx() {
	printf "OpenPEEC 1 0\ntitle = bodies\ncapacitance = 1\nnode = 1 3 0 0\nwire = 3 0 0 3.2 0 0 1e-3 5.8e7 1\nport = 1 0 50\n$1\nfrequency = 1e4 1e4 0\nend\n" > "$WORK/db_y.peec"
	(cd "$WORK" && "$PEEC" -n 1 db_y.peec > db_y.out 2>&1) || true
	grep -c "$2" "$WORK/db_y.out" || true
}
r1='drod = -1 0 0 1 0 0 0.2 0'; r2='drod = 0.55 -1 0 0.55 1 0 0.2 0'; ring='drod = 0 0 -0.02 0 0 0.02 0.2 0.15 1 24 1 5'
db1='\*\*\*.*\(dball\|drod\)'
set -- $({
	dbx 'dball = 0 0 0 1 4 9\ndball = 0 0 0 1 4 9' "$db1"
	for n in 1 4; do dbx "$r1 $n 12 2 5\n$r2 $n 12 2 5" "$db1"; done
	dbx 'dball = 0 0 0 0.25 2 5\ndball = 0.48 0 0 0.25 2 5' "$db1"
	dbx 'drod = -1 0 0 0 0 0 0.2 0 4 12 2 5\ndrod = 0 0 0 1 0 0 0.2 0 4 12 2 5' "$db1"
	dbx "$ring\ndrod = 0.02 -0.02 0 0.02 0.02 0 0.2 0.15 1 24 1 5" "$db1"
	dbx 'dball = 0 0 0 1 6 4\ndielectric = 0.5 0.5 0.5 1 0 0 0 1 0 1 4 1 1 1' "$db1"
	dbx 'dball = 0 0 0 1 1 4\ndielectric = 0.55 0.55 -0.5 1 0 0 0 1 0 1 4 1 1 1' "$db1"
	dbx 'drod = 0 0 -1 0 0 1 1 0.5 3 12 2 4\ndielectric = -0.3 -0.41 -1 0.6 0 0 0 0.82 0 2 4 1 1 1' "$db1"
	dbx 'dball = 0 0 0 1 2 2\ndball = 0 0 0 0.99 3 10' 'meshed surfaces cross'
	dbx 'drod = -1 0 0 0 0 0 0.2 0 4 12 2 5\ndrod = 1e-9 0 0 1 0 0 0.2 0 4 16 3 5' 'normal end'
	dbx "$ring\ndrod = 0.175 -0.02 0 0.175 0.02 0 0.2 0.15 1 24 1 5" 'normal end'
	dbx "$ring\ndrod = 0 0 -1 0 0 1 0.1 0 4 12 2 3" 'normal end'
	dbx 'drod = 0 0 -1 0 0 1 1 0.5 3 12 2 4\ndielectric = -0.3 -0.4 -1 0.6 0 0 0 0.8 0 2 4 2 2 2' 'normal end'
} | awk 'BEGIN {b = ""} {s += ($1 > 0); if ($1 == 0) b = b " " NR} END {printf "%d %d%s\n", NR, s, b}')
if [ "$1 $2" = "14 14" ]; then
	printf "%-24s -> OK (10 rejected, 4 accepted)\n" "dball exact overlap"
else
	printf "%-24s -> NG (%s/14, wrong :%s)\n" "dball exact overlap" "$2" "$(shift 2; printf ' %s' "$@")" >&2
	status=1
fi
# 面をまたぐ導体のセル : 誘電体を詰めた同軸で、導体の面を誘電体の多面体から半目回しても
# C' = 2 pi eps0 er / ln(b/a) (長さ 2 と 1 の差。セルに媒質を 1 つしか持たせないと -24 % で、分割しても収束しない)
dbcx() {
	awk -v l="$1" -v nz="$2" -v n=16 'BEGIN { PI = 4 * atan2(1, 1); s = sin(PI / n); c = cos(PI / n); f = "%.10g %.10g 0"; k = "capacitance = 1\n";
		a = sprintf(f, 0.5 * s, -0.5 * c); b = sprintf(f, 0.2 * s, -0.2 * c); t = "tube = 0 0 0 0 0 " l " ";
		print "OpenPEEC 1 0\n" k "node = 1 " a "\nnode = 2 " b "\n" t a " 1e-4 5.8e7 " n " " nz "\n" t b " 1e-4 5.8e7 " n " " nz;
		print "drod = 0 0 0 0 0 " l " 0.5 0.2 " nz " " n " 3 3\nport = 1 2 50\nfrequency = 1e4 1e4 0\nend" }' > "$WORK/dbcx.peec"
	run dbcx.peec
	awk -F, 'NR == 2 { printf "%.10g", -1 / (8 * atan2(1, 1) * $2 * $4) }' "$csv"
}
awk -v a="$(dbcx 1 2)" -v b="$(dbcx 2 4)" 'BEGIN { e = 8 * atan2(1, 1) * 8.8541878128e-12 * 3 / log(2.5); d = (b - a - e) / e; if (d < 0) d = -d; ok = (a > 0) && (b > a) && (d <= 0.01);
	printf "%-24s C=%.2f pF/m (theory %.2f) -> %s (<= 1%%)\n", "drod filled coax", 1e12 * (b - a), 1e12 * e, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' || status=1
# 表面のすぐ内側に埋めた線は、面の中央 (多面体の外になる) でも角でも誘電体の中 : 周の分割 12 (面の中央) = 24 (深さ 0.01、er 10)
dbem() {
	awk -v n="$1" 'BEGIN { h = 4 * atan2(1, 1) / n; p = sprintf("%.10g %.10g", 0.99 * sin(h), -0.99 * cos(h));
		print "OpenPEEC 1 0\ncapacitance = 1\nnode = 1 " p " 0.8\nwire = " p " 0.8 " p " 1.2 1e-3 5.8e7 4\ndrod = 0 0 0 0 0 2 1 0 " n / 3 " " n " 3 10\nport = 1 0 50\nfrequency = 1e4 1e4 0\nend" }' > "$WORK/dbem.peec"
	run dbem.peec
	awk -F, 'NR == 2 { printf "%.10g", -1 / (8 * atan2(1, 1) * $2 * $4) }' "$csv"
}
awk -v a="$(dbem 12)" -v b="$(dbem 24)" 'BEGIN { d = (a - b) / b; if (d < 0) d = -d; ok = (b > 0) && (d <= 0.1);
	printf "%-24s C=%.2f / %.2f pF -> %s (<= 10%%)\n", "drod embedded wire", 1e12 * a, 1e12 * b, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' || status=1
# 使えない指定 : 分割 0、εr < 1、交差、地板の下、内半径 > 外半径、eps_inf だけ、遅延、容量なし、ブリックとの重なり (一部 / 全部)、分散 + spice
dbbad=0
n=0
for ed in 's/ 1 6 4$/ 1 0 4/' 's/ 1 6 4$/ 1 6 0.5/' 's/^dball = .*/&\ndball = 0.8 0 0 0.5 3 2/' 's/^dball = .*/&\ngroundplane = -0.5/' 's/^dball = .*/drod = 0 0 -1 0 0 1 0.4 0.5 4 8 2 3/' \
          's/ 1 6 4$/ 1 6 4 0 2/' 's/^capacitance = 1/&\nretardation = 1/' 's/^capacitance = 1/capacitance = 0/' 's/^dball = .*/&\ndielectric = 0.5 0 0 1 0 0 0 1 0 0.1 2 1 1 1/' 's/^dball = .*/&\ndielectric = -2 -2 -2 4 0 0 0 4 0 4 2 1 1 1/' \
          's/ 1 6 4$/ 1 6 4 0 2 1e3/; s/^capacitance = 1/&\nspice = 1/'; do
	sed "$ed" "$SRC/dball.peec" > "$WORK/db_bad.peec"
	n=$((n + 1))
	(cd "$WORK" && "$PEEC" -n 1 db_bad.peec > db_bad.out 2>&1) && dbbad=1
	grep -q '\*\*\*.*\(dball\|drod\)' "$WORK/db_bad.out" || dbbad=1
done
if [ "$dbbad" = 0 ]; then
	printf "%-24s -> OK (%d/11 unusable bodies rejected)\n" "dball guard" $n
else
	printf "%-24s -> NG\n" "dball guard" >&2
	status=1
fi

# (cg) 円筒・円錐台の面導体 (tube)。tube_dc.peec の先頭コメント (1) - (4)
echo "--- curved surfaces (tube)"
cp "$SRC/tube_dc.peec" "$WORK/"
run tube_dc.peec
chk "tube Rdc (octagon)" "$(getR)" "$(awk 'BEGIN {PI = 4 * atan2(1, 1); printf "%.12g", 0.05 / (5.8e7 * 1e-4 * 16 * 0.01 * sin(PI / 8))}')" 1e-5
# 円錐台 : 縁の頂点を全部つなぐ (斜めの軸)
awk 'BEGIN {
	PI = 4 * atan2(1, 1); n = 24; printf "OpenPEEC 1 0\ntitle = cone\nnodetol = 1e-7\n";
	# 軸 (3, 0, 4)/5 x 30 mm、始点の向き (4, 0, -3)/5、もう 1 本の向き = 軸 x 始点の向き = (0, 1, 0)
	printf "tube = 0.01 0.02 0.03 0.018 0 0.024 %.15g 0.02 %.15g 1e-4 5.8e7 %d 8 1 2\n", 0.01 + 0.008, 0.03 - 0.006, n;
	for (e = 0; e < 2; e++) for (i = 0; i < n; i++) {
		r = 0.01 * (1 + e); c = r * cos(2 * PI * i / n); s = r * sin(2 * PI * i / n);
		printf "node = %d %.15g %.15g %.15g\n", (100 * e) + i + 1, 0.01 + (0.018 * e) + (0.8 * c), 0.02 + s, 0.03 + (0.024 * e) - (0.6 * c);
		if (i > 0) printf "resistor = %d %d 1e-9\n", (100 * e) + 1, (100 * e) + i + 1
	}
	printf "port = 1 101 50\nfrequency = 1 1 0\nend\n"
}' > "$WORK/tube_cone.peec"
run tube_cone.peec
chk "tube cone Rdc" "$(getR)" "$(awk 'BEGIN {printf "%.12g", sqrt((0.03 ^ 2) + (0.01 ^ 2)) * log(2) / (8 * atan2(1, 1) * 5.8e7 * 1e-4 * 0.01)}')" 0.01
# 球 : 緯度方向 nb 枚の円錐台 (極に半径 a sin(π/(2 nb)) の穴)、経度方向 2 nb 面
for nb in 4 8; do
	awk -v nb=$nb 'BEGIN {
		PI = 4 * atan2(1, 1); a = 0.1; h = (PI - (PI / nb)) / nb; t0 = PI / (2 * nb); printf "OpenPEEC 1 0\ntitle = sphere\ncapacitance = 1\n";
		for (i = 0; i < nb; i++) {t = t0 + (i * h); u = t + h; printf "tube = 0 0 %.15g 0 0 %.15g %.15g 0 %.15g 1e-4 5.8e7 %d 1 1 %.15g\n", -a * cos(t), a * (cos(t) - cos(u)), a * sin(t), -a * cos(t), 2 * nb, sin(u) / sin(t)}
		printf "node = 1 %.15g 0 %.15g\nport = 1 0 50\nfrequency = 1e4 1e4 0\nend\n", a * sin(t0), -a * cos(t0)
	}' > "$WORK/tube_sph.peec"
	run tube_sph.peec
	[ $nb = 4 ] && tubec=$(getC)
done
chk "tube sphere C (extr.)" "$(awk -v a="$tubec" -v b="$(getC)" 'BEGIN {printf "%.8g", b + ((b - a) / 3)}')" 1.112650e-11 0.01
echo "  (C at 4 / 8 bands : $tubec / $(getC))"
tubebad=0
for ed in 's/ 8 4$/ 2 4/' 's/ 8 4$/ 8 0/' 's/ 8 4$/ 8 4 1 0/' 's/0.01 0 0 1e-4/0.01 0 0.01 1e-4/' 's/ 5.8e7 8 4$//' 's/0 0 0.05 0.01/0 0 0 0.01/'; do
	sed "/^tube/$ed" "$SRC/tube_dc.peec" > "$WORK/tube_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 tube_bad.peec > tube_bad.out 2>&1) && tubebad=1
	grep -q '\*\*\*.*tube' "$WORK/tube_bad.out" || tubebad=1
done
if [ "$tubebad" = 0 ]; then
	printf "%-24s -> OK (6/6 malformed inputs rejected)\n" "tube guard"
else
	printf "%-24s -> NG\n" "tube guard" >&2
	status=1
fi

echo "--- current / charge distribution"
# (s) 単線 8 分割、容量なし : 電荷が溜まらないので全区間に同じ 1A が流れる
#     (キルヒホッフの電流則。分割数・周波数・材料に依らず厳密)
cp "$SRC/wire_dist.peec" "$WORK/"
run wire_dist.peec
awk -F, '($1 == "I") && ($2 == 1) {
	n++; d = $10 - 1.0; ad = (d < 0) ? -d : d; if (ad > mx) mx = ad;
	ai = ($9 < 0) ? -$9 : $9; if (ai > mi) mi = ai;
}
END {
	ok = (n == 8) && (mx <= 1e-9) && (mi <= 1e-9);
	printf "%-24s segments=%d max||I|-1|=%.3e max|Im|=%.3e -> %s\n",
		"wire I continuity", n, mx, mi, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/dist.csv" || status=1

# (t) 同じ構成に capacitance = 1 : ポートは 1A を入れて 1A を出すので
#     構造の総電荷は 0 のまま (max|q| に対する相対値で判定)
sed 's/^distribution = 1/capacitance = 1\ndistribution = 1/' "$SRC/wire_dist.peec" > "$WORK/wire_dist_cap.peec"
run wire_dist_cap.peec
awk -F, '($1 == "Q") && ($2 == 1) {
	n++; sr += $8; si += $9; if ($10 > mx) mx = $10;
}
END {
	rel = (mx > 0) ? sqrt(sr * sr + si * si) / mx : 1;
	ok = (n > 0) && (rel <= 1e-6);
	printf "%-24s cells=%d |sum q|/max|q|=%.3e -> %s\n",
		"wire charge neutrality", n, rel, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/dist.csv" || status=1

# (ao) 多ポート : dist.csv はポートごとに 1 組出る (Z 行列の第 j 列)。
#      独立な 2 線に 1 ポートずつ置くと、ポート j 励振では線 j に厳密に 1A、
#      他方は開放なので厳密に 0A になる (KCL のみで決まり、分割数・周波数・
#      部分要素の値に依存しない)。port 列の取り違えがあれば即座に落ちる。
cp "$SRC/twoport_dist.peec" "$WORK/"
run twoport_dist.peec
awk -F, '$1 == "I" {
	n++; want = (((($2 + 0) == 1) && (($3 + 0) < 4)) ||
	             ((($2 + 0) == 2) && (($3 + 0) >= 4))) ? 1 : 0;
	d = $10 - want; ad = (d < 0) ? -d : d; if (ad > mx) mx = ad;
}
END {
	ok = (n == 16) && (mx <= 1e-12);
	printf "%-24s rows=%d max||I|-expected|=%.3e -> %s\n",
		"two-port I per port", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/dist.csv" || status=1

echo "--- thread invariance (OpenMP)"
# (u) スレッド数を変えても出力が一致すること。
#     並列化しているのは部分インダクタンス充填・電位係数充填・LU 分解の
#     残余行列更新で、いずれも要素ごとに独立 (順序依存の加算が無い) なので
#     結果はビット単位で一致する。
#     plate_cap は未知数 225 で LU の並列経路 (n-k > 64) も通る。
cp "$SRC/plate_cap.peec" "$WORK/"
(cd "$WORK" && "$PEEC" -n 1 plate_cap.peec > /dev/null)
cp "$csv" "$WORK/zin_n1.csv"
(cd "$WORK" && "$PEEC" -n 4 plate_cap.peec > /dev/null)
if cmp -s "$WORK/zin_n1.csv" "$csv"; then
	printf "%-24s -> OK (-n 1 と -n 4 が完全一致)\n" "thread invariance"
else
	printf "%-24s -> NG (-n 1 と -n 4 が不一致)\n" "thread invariance" >&2
	status=1
fi

# (am) 近傍界も観測点ごとに独立なので同じくビット一致する (near.csv で判定)。
cp "$SRC/dipole_near.peec" "$WORK/"
(cd "$WORK" && "$PEEC" -n 1 dipole_near.peec > /dev/null)
cp "$WORK/near.csv" "$WORK/near_n1.csv"
(cd "$WORK" && "$PEEC" -n 4 dipole_near.peec > /dev/null)
if cmp -s "$WORK/near_n1.csv" "$WORK/near.csv"; then
	printf "%-24s -> OK (-n 1 と -n 4 が完全一致)\n" "near thread invariance"
else
	printf "%-24s -> NG (-n 1 と -n 4 が不一致)\n" "near thread invariance" >&2
	status=1
fi

# (ar) 平面波の近傍界 (nearpw.csv) も同じくビット一致する
cp "$SRC/dipole_pw_near.peec" "$WORK/"
(cd "$WORK" && "$PEEC" -n 1 dipole_pw_near.peec > /dev/null)
cp "$WORK/nearpw.csv" "$WORK/nearpw_n1.csv"
(cd "$WORK" && "$PEEC" -n 4 dipole_pw_near.peec > /dev/null)
if cmp -s "$WORK/nearpw_n1.csv" "$WORK/nearpw.csv"; then
	printf "%-24s -> OK (-n 1 と -n 4 が完全一致)\n" "nearpw thread invariance"
else
	printf "%-24s -> NG (-n 1 と -n 4 が不一致)\n" "nearpw thread invariance" >&2
	status=1
fi

echo "--- SPICE netlist export (spice = 1)"
# (bn) 準静的な PEEC 等価回路 (peec.cir) を OpenPEEC の集中定数に読み戻し、元の
#      PEEC と同じ Zin / S になること (書き出しが近似を含まないことの判定)。
#      変換は SPICE の素子行 (R / C / L / K / T) を resistor / capacitor / inductor /
#      mutual / tline に置き換えるだけで、節点 N<id> -> id、内部節点 X<k> -> 1000000 + k。
#      元の .peec からポートと周波数の行を写す
cir2peec() {
	awk 'function nd(s) {
		if (s == "0") return 0;
		if (s ~ /^N[0-9]+$/) return substr(s, 2) + 0;
		if (s ~ /^X[0-9]+$/) return 1000000 + substr(s, 2);
		bad = 1; return -1
	}
	FNR == NR {
		if ((NF == 0) || ($1 ~ /^\*/)) next;
		if ($1 ~ /^\./) { if ($1 == ".end") ended = 1; next }
		t = toupper(substr($1, 1, 1));
		if (t == "R") out[++n] = "resistor = " nd($2) " " nd($3) " " $4;
		else if (t == "C") out[++n] = "capacitor = " nd($2) " " nd($3) " " $4;
		else if (t == "L") out[++n] = "inductor = " $1 " " nd($2) " " nd($3) " " $4;
		else if (t == "K") out[++n] = "mutual = " $2 " " $3 " " $4;
		else if (t == "T") { z = $6; sub(/^Z0=/, "", z); d = $7; sub(/^TD=/, "", d);
			out[++n] = "tline = " nd($2) " " nd($3) " " nd($4) " " nd($5) " " z " " d }
		else bad = 1;
		next
	}
	/^(port|frequency) = / { keep[++m] = $0 }
	END {
		if (bad || !ended) { print "*** cir2peec : malformed netlist" > "/dev/stderr"; exit 1 }
		print "OpenPEEC 1 0"; print "title = re-imported SPICE netlist";
		for (i = 1; i <= n; i++) print out[i];
		for (i = 1; i <= m; i++) print keep[i];
		print "end"
	}' "$1" "$2"
}
# spexp <label> <元の .peec (spice = 1 を含む)> : 書き出し -> 読み戻し -> zin.csv の比較
spexp() {
	cp "$2" "$WORK/sp_orig.peec"
	run sp_orig.peec
	cp "$csv" "$WORK/zin_sp_orig.csv"
	cp "$WORK/peec.cir" "$WORK/sp_orig.cir"
	cp "$log" "$WORK/sp_orig.log"
	if cir2peec "$WORK/sp_orig.cir" "$2" > "$WORK/sp_re.peec"; then
		run sp_re.peec
		paste -d, "$WORK/zin_sp_orig.csv" "$csv" | awk -F, -v lb="$1" 'NR > 1 {
			e = sqrt((($10 - $3) ^ 2) + (($11 - $4) ^ 2)) / sqrt(($3 ^ 2) + ($4 ^ 2)); if (!(e <= mx)) mx = e; n++
		} END {
			ok = (n > 0) && (mx <= 1e-7);
			printf "%-24s rows=%d max rel=%.3e -> %s (<= 1e-7)\n", lb, n, mx, ok ? "OK" : "NG";
			exit ok ? 0 : 1
		}' || status=1
	else
		printf "%-24s -> NG (netlist could not be converted)\n" "$1" >&2
		status=1
	fi
}
# (1) 集中定数 (R / C / 結合 L / 線路) を含む 2 線 + S パラメータも比較
spexp "spice reimport (mixed)" "$SRC/spice_export.peec"
cp "$WORK/peec.s2p" "$WORK/sp_re.s2p"
(cd "$WORK" && "$PEEC" -n 2 sp_orig.peec > /dev/null)
paste "$WORK/peec.s2p" "$WORK/sp_re.s2p" | awk '$1 !~ /^[!#]/ && NF == 18 {
	for (i = 2; i <= 9; i++) {d = $i - $(i + 9); if (d < 0) d = -d; if (!(d <= mx)) mx = d}; n++
} END {
	ok = (n == 5) && (mx <= 1e-8);
	printf "%-24s rows=%d max|dS|=%.3e -> %s (<= 1e-8)\n", "spice reimport S", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# (2) ネットリストの整合 : 素子名が一意、K は定義済みの L を参照し 0 < |k| < 1、L > 0、
#     セル数と結合数がログと一致、.end で終わる
awk 'FNR == NR {if ($1 == "spice") {split($0, a, "("); split(a[2], b, " "); nc = b[1]; nk = b[3]}; next}
($1 ~ /^\*/) || (NF == 0) {next}
$1 == ".end" {ended = 1; next}
{
	if ($1 in seen) dup++; seen[$1] = 1;
	t = substr($1, 1, 1);
	if (t == "L") {if (!($4 > 0)) bad++; ls[$1] = 1; if ($1 ~ /^LS/) ncell++}
	if (t == "K") {kk[++nkl] = $0; if ($1 ~ /^KS/) nks++}
}
END {
	for (i = 1; i <= nkl; i++) {split(kk[i], f, " "); k = f[4] + 0; if (!((f[2] in ls) && (f[3] in ls) && (k != 0) && (k > -1) && (k < 1))) badk++}
	ok = ended && (dup == 0) && (bad == 0) && (badk == 0) && (ncell == nc) && (nks == nk) && (nc > 0);
	printf "%-24s cells=%d couplings=%d dup=%d badL=%d badK=%d -> %s\n", "spice netlist integrity", ncell, nks, dup + 0, bad + 0, badk + 0, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/sp_orig.log" "$WORK/sp_orig.cir" || status=1
# (2b) SPICE では使えないインダクタの名前 (区切り文字、注釈、式、大文字と小文字だけの違い) : 素子名は英数字だけで、
#      大文字に直しても一意、K は名前の指す L を番号で参照する
printf 'OpenPEEC 1 0\ntitle = odd names\nspice = 1\ninductor = a,b 1 2 1e-6\ninductor = L;1 2 3 2e-6\ninductor = La 3 4 3e-6\ninductor = la 4 5 4e-6\ninductor = x=y 5 0 5e-6\nmutual = la a,b 0.25\nport = 1 0 50\nfrequency = 1e6 1e7 1\nend\n' > "$WORK/sp_name.peec"
run sp_name.peec
awk '($1 ~ /^\*/) || ($1 ~ /^\./) || (NF == 0) {next}
{
	u = toupper($1); if ((u in v) || (u !~ /^[A-Z][A-Z0-9_]*$/)) bad++;
	v[u] = $4 + 0; n++; if (u ~ /^K/) {k1 = toupper($2); k2 = toupper($3)}
}
END {
	ok = (n == 6) && (bad == 0) && (k1 in v) && (k2 in v) && ((v[k1] * 1e6) > 3.999) && ((v[k1] * 1e6) < 4.001) && ((v[k2] * 1e6) > 0.999) && ((v[k2] * 1e6) < 1.001);
	printf "%-24s elements=%d bad names=%d -> %s\n", "spice element names", n, bad + 0, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/peec.cir" || status=1
# (3) 地板 + 4 ポート (鏡像込みの Lp / C)
awk '{print} /^title = /{print "spice = 1"}' "$SRC/mm_twinline.peec" > "$WORK/sp_twin.peec"
spexp "spice reimport (gp 4-port)" "$WORK/sp_twin.peec"
cp "$WORK/sp_orig.cir" "$WORK/sp_twin_full.cir"
# (4) 面導体 + 誘電体 (過剰容量 C_e の枝、約 14 万本の K)
awk '{print} /^title = /{print "spice = 1"}' "$SRC/diel_pp.peec" > "$WORK/sp_diel.peec"
spexp "spice reimport (diel)" "$WORK/sp_diel.peec"
# C_e の枝の数 = 全セル - 面導体のセル (8 x 8 格子 2 枚 : 2 (8 x 9 + 9 x 8) = 288)
chk "spice dielectric C_e" "$(grep -c '^CE' "$WORK/sp_orig.cir")" \
	"$(grep '^geometry' "$WORK/sp_orig.log" | sed 's/.*-> \([0-9]*\) cells.*/\1/' | awk '{print $1 - 288}')" 1e-9
# 分散のある誘電体 (Debye / Lorentz / Drude / 導電率) の過剰容量は R / L / C の枝で厳密に書ける。tanδ は因果的でないので拒否
sed -e 's/^title = .*/&\nspice = 1/' -e 's/ 8 8$/ 2 2/' -e 's/^dielectric = .*/dielectric = 0 0 0  0.04 0 0  0 0.04 0  0.0004 6 2 2 2 0 2 1e4 1 lorentz 1e5 3 5e4 drude 2e5 1e5 sigma 1e-6/' -e 's/^frequency = .*/frequency = 1e3 1e7 12 log/' "$SRC/diel_lorentz2.peec" > "$WORK/sp_disp.peec"
spexp "spice reimport (disp.)" "$WORK/sp_disp.peec"
# (5) 結合の打ち切り : |k| <= 0.05 を省いた本数がログの dropped と全結合からの数え上げに一致
sed 's/^spice = 1$/spice = 1 0.05/' "$WORK/sp_twin.peec" > "$WORK/sp_twin_k.peec"
run sp_twin_k.peec
awk -v kept="$(grep -c '^KS' "$WORK/peec.cir")" \
    -v drop="$(grep '^spice :' "$log" | sed 's/.*, \([0-9]*\) dropped.*/\1/')" '
$1 ~ /^KS/ {k = $4 + 0; if (k < 0) k = -k; if (k > 0.05) big++; else small++}
END {
	ok = (big == kept) && (small == drop) && (small > 0) && (big > 0);
	printf "%-24s kept=%d (expect %d) dropped=%d (expect %d) -> %s\n", "spice kmin threshold", kept, big, drop, small, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/sp_twin_full.cir" || status=1
# (6) 準静的な R / L / C で書けない入力は拒否 : 圧縮、basis = 1、損失のある線路、kmin >= 1
nbad=0
awk '{print} /^title = /{print "spice = 1"}' "$SRC/compress_cap.peec" > "$WORK/sp_bad1.peec"
awk '{print} /^title = /{print "spice = 1"}' "$SRC/basis_dipole.peec" > "$WORK/sp_bad2.peec"
awk '{print} /^title = /{print "spice = 1"}' "$SRC/tline_matched.peec" > "$WORK/sp_bad3.peec"
sed 's/^spice = 1$/spice = 1 1.5/' "$SRC/spice_export.peec" > "$WORK/sp_bad4.peec"
sed 's/ 2 0 2 1e4 .*/ 2 0.01/' "$WORK/sp_disp.peec" > "$WORK/sp_bad5.peec"
for k in 1 2 3 4 5; do
	if (cd "$WORK" && "$PEEC" -n 1 "sp_bad$k.peec" > sp_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
done
if [ "$nbad" -eq 5 ]; then
	printf "%-24s -> OK (5/5 unsupported inputs rejected)\n" "spice parser guard"
else
	printf "%-24s -> NG (%d/5 unsupported inputs rejected)\n" "spice parser guard" "$nbad" >&2
	status=1
fi

echo "--- Touchstone 2.0 (touchstone = 2)"
# (bo) peec.ts の S と [Reference] から Z = sqrt(Zr) (I - S)^-1 (I + S) sqrt(Zr) を
#      awk の複素 Gauss-Jordan で組み直し、星形の抵抗回路の閉形式 Z と比べる
#      (ts2_star.peec の先頭コメント)。書式 ([Version] / [Number of Ports] /
#      [Number of Frequencies] / [Reference] / [Network Data] ... [End]) と点数も判定する。
# ts2z <label> <peec.ts> : -v rs = 各端子の直列抵抗、r0 / c0 = 中心の R || C
ts2z() {
	awk -v lb="$1" -v rs="10 20 30" -v r0=40 -v c0=10e-12 '
	function cdiv(ar, ai, br, bi,   d) { d = (br * br) + (bi * bi); QR = ((ar * br) + (ai * bi)) / d; QI = ((ai * br) - (ar * bi)) / d }
	/^\[Number of Ports\]/ { np = $4 + 0; next }
	/^\[Number of Frequencies\]/ { nf = $4 + 0; next }
	/^\[Reference\]/ { for (i = 2; i <= NF; i++) zr[i - 1] = $i + 0; nref = NF - 1; next }
	/^\[Two-Port Data Order\]/ { order = $4; next }
	/^\[Network Data\]/ { data = 1; next }
	/^\[End\]/ { ended = 1; data = 0; next }
	data && !/^!/ { for (i = 1; i <= NF; i++) v[++nv] = $i + 0 }
	END {
		split(rs, R, " "); PI = atan2(0, -1);
		per = 1 + (2 * np * np); nrow = nv / per;
		for (k = 0; k < nrow; k++) {
			base = k * per; f = v[base + 1]; w = 2 * PI * f;
			# Z0 = 1/(1/r0 + j w c0)
			cdiv(1, 0, 1 / r0, w * c0); z0r = QR; z0i = QI;
			# A = I - S、B = I + S (行優先 S_ij)
			for (i = 1; i <= np; i++) for (j = 1; j <= np; j++) {
				sr = v[base + 2 + (2 * (((i - 1) * np) + (j - 1)))]; si = v[base + 3 + (2 * (((i - 1) * np) + (j - 1)))];
				ar[i, j] = ((i == j) ? 1 : 0) - sr; ai[i, j] = -si;
				br[i, j] = ((i == j) ? 1 : 0) + sr; bi[i, j] = si;
			}
			# Gauss-Jordan (部分ピボット) : A X = B
			for (c = 1; c <= np; c++) {
				pv = c; best = (ar[c, c] ^ 2) + (ai[c, c] ^ 2);
				for (r = c + 1; r <= np; r++) if (((ar[r, c] ^ 2) + (ai[r, c] ^ 2)) > best) { best = (ar[r, c] ^ 2) + (ai[r, c] ^ 2); pv = r }
				if (pv != c) for (j = 1; j <= np; j++) {
					t = ar[c, j]; ar[c, j] = ar[pv, j]; ar[pv, j] = t; t = ai[c, j]; ai[c, j] = ai[pv, j]; ai[pv, j] = t;
					t = br[c, j]; br[c, j] = br[pv, j]; br[pv, j] = t; t = bi[c, j]; bi[c, j] = bi[pv, j]; bi[pv, j] = t
				}
				pr = ar[c, c]; pi = ai[c, c];
				for (j = 1; j <= np; j++) {
					cdiv(ar[c, j], ai[c, j], pr, pi); ar[c, j] = QR; ai[c, j] = QI;
					cdiv(br[c, j], bi[c, j], pr, pi); br[c, j] = QR; bi[c, j] = QI
				}
				for (r = 1; r <= np; r++) if (r != c) {
					fr = ar[r, c]; fi = ai[r, c];
					for (j = 1; j <= np; j++) {
						ar[r, j] -= (fr * ar[c, j]) - (fi * ai[c, j]); ai[r, j] -= (fr * ai[c, j]) + (fi * ar[c, j]);
						br[r, j] -= (fr * br[c, j]) - (fi * bi[c, j]); bi[r, j] -= (fr * bi[c, j]) + (fi * br[c, j])
					}
				}
			}
			for (i = 1; i <= np; i++) for (j = 1; j <= np; j++) {
				sc = sqrt(zr[i] * zr[j]); zr_ = sc * br[i, j]; zi_ = sc * bi[i, j];
				er = z0r + ((i == j) ? R[i] : 0); ei = z0i;
				e = sqrt(((zr_ - er) ^ 2) + ((zi_ - ei) ^ 2)) / sqrt((er * er) + (ei * ei));
				if (!(e <= mx)) mx = e; n++
			}
		}
		ok = ended && (nref == np) && (nrow == nf) && (n == nf * np * np) && (mx <= 1e-7) && ((np != 2) || (order == "12_21"));
		printf "%-24s ports=%d freqs=%d elems=%d max rel=%.3e -> %s (<= 1e-7)\n", lb, np, nrow, n, mx, ok ? "OK" : "NG";
		exit ok ? 0 : 1
	}
	' "$2"
}
# (1)(2) 3 ポート、基準抵抗 50 / 75 / 100 ohm
cp "$SRC/ts2_star.peec" "$WORK/"
run ts2_star.peec
cp "$WORK/peec.ts" "$WORK/ts2_3.ts"
cp "$WORK/peec.s3p" "$WORK/ts2_3.s3p"
ts2z "ts2 Z (3-port)" "$WORK/ts2_3.ts" || status=1
awk 'BEGIN { ok = 0 } /^\[Version\] 2\.0$/ { ok++ } /^\[Reference\] 50 75 100$/ { ok++ } /^# Hz S RI R 50$/ { ok++ } END {
	printf "%-24s -> %s (%d/3 header lines)\n", "ts2 header", (ok == 3) ? "OK" : "NG", ok; exit (ok == 3) ? 0 : 1
}' "$WORK/ts2_3.ts" || status=1
# 判定の感度 : 基準抵抗を port#1 の 1 個 (Touchstone 1.1 の制約) にすると一致しない
sed 's/^\[Reference\] .*/[Reference] 50 50 50/' "$WORK/ts2_3.ts" > "$WORK/ts2_bad.ts"
if ts2z "ts2 Z (single z0)" "$WORK/ts2_bad.ts" > "$WORK/ts2_bad.out" 2>&1; then
	printf "%-24s -> NG (single-reference S still matched the closed form)\n" "ts2 sensitivity" >&2
	status=1
else
	printf "%-24s -> OK (single-reference S rejected, max %s)\n" "ts2 sensitivity" "$(awk '{print $(NF-4)}' "$WORK/ts2_bad.out")"
fi
# (3) 2 ポート版 : [Two-Port Data Order] 12_21 と行優先 S11 S12 S21 S22
sed '/^port = 3/d' "$SRC/ts2_star.peec" > "$WORK/ts2_two.peec"
run ts2_two.peec
ts2z "ts2 Z (2-port)" "$WORK/peec.ts" || status=1
# (4) 後方互換 : キーが無ければ peec.ts を作らず、peec.s3p はキーの有無で同一。
#     touchstone = 3 は拒否
sed '/^touchstone = /d' "$SRC/ts2_star.peec" > "$WORK/ts2_off.peec"
rm -f "$WORK/peec.ts"
run ts2_off.peec
if [ ! -f "$WORK/peec.ts" ] && cmp -s "$WORK/peec.s3p" "$WORK/ts2_3.s3p"; then
	printf "%-24s -> OK (no peec.ts, peec.s3p identical)\n" "ts2 default off"
else
	printf "%-24s -> NG (peec.ts written or peec.s3p changed without the key)\n" "ts2 default off" >&2
	status=1
fi
sed 's/^touchstone = 2$/touchstone = 3/' "$SRC/ts2_star.peec" > "$WORK/ts2_bad.peec"
if (cd "$WORK" && "$PEEC" -n 1 ts2_bad.peec > ts2_bad.out 2>&1); then
	printf "%-24s -> NG (touchstone = 3 accepted)\n" "ts2 parser guard" >&2
	status=1
else
	printf "%-24s -> OK (touchstone = 3 rejected)\n" "ts2 parser guard"
fi

echo "--- S-parameter blocks (sparam)"
# (bp) Touchstone ファイルの S パラメータを N ポートの素子にする (sparam_line.peec の
#      先頭コメント)。期待値は閉形式 (電信方程式)、ファイルに書いた S そのもの (往復)、
#      補間の手計算、組み込みの tline。
# (1) 75 ohm 線路を 50 ohm 基準の S で読み、30 ohm || 5 pF で終端した Zin
cp "$SRC/sparam_line.peec" "$SRC/sparam_line.s2p" "$WORK/"
run sparam_line.peec
awk -F, 'NR > 1 {
	PI = atan2(0, -1); z0 = 75; t = 2 * PI * $2 * 1e-9; c = cos(t); s = sin(t);
	gr = 1 / 30; gi = 2 * PI * $2 * 5e-12; gg = (gr * gr) + (gi * gi); zlr = gr / gg; zli = -gi / gg;
	# Zin = Z0 (ZL cos t + j Z0 sin t)/(Z0 cos t + j ZL sin t)
	nr = zlr * c; ni = (zli * c) + (z0 * s); dr = (z0 * c) - (zli * s); di = zlr * s; dd = (dr * dr) + (di * di);
	er = z0 * ((nr * dr) + (ni * di)) / dd; ei = z0 * ((ni * dr) - (nr * di)) / dd;
	e = sqrt((($3 - er) ^ 2) + (($4 - ei) ^ 2)) / sqrt((er * er) + (ei * ei)); if (!(e <= mx)) mx = e; n++
} END {
	ok = (n == 10) && (mx <= 1e-8);
	printf "%-24s freqs=%d max rel err=%.3e -> %s (<= 1e-8)\n", "sparam line Zin", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$csv" || status=1
# (2) 往復 : 非相反で要素がすべて異なる S (|S_ij| = 0.02 + 0.02 i + 0.05 j、
#     偏角 20 i - 35 j + 0.9 f/MHz [deg]) を書式・単位・版を変えて書き、ポートの z0 を
#     基準抵抗に合わせて解いた S (peec.ts、2.0 の行優先 RI) がその値に戻ること
# spgen <ports> <RI|MA|DB> <Hz|kHz|MHz|GHz> <1|2> <基準抵抗 (空白区切り)> : 標準出力へ
spgen() {
	awk -v np="$1" -v fmt="$2" -v un="$3" -v ver="$4" -v refs="$5" 'BEGIN {
		PI = atan2(0, -1); nr = split(refs, R, " ");
		sc = (un == "Hz") ? 1 : ((un == "kHz") ? 1e3 : ((un == "MHz") ? 1e6 : 1e9));
		print "! sparam round-trip test (non-reciprocal, all entries distinct)";
		if (ver == 2) print "[Version] 2.0";
		printf "# %s S %s R %s\n", un, fmt, R[1];
		if (ver == 2) {
			printf "[Number of Ports] %d\n", np;
			if (np == 2) print "[Two-Port Data Order] 12_21";
			print "[Number of Frequencies] 3";
			# [Reference] は 2 行に分ける (続きの行の読み取り)
			printf "[Reference] %s\n", R[1]; line = "";
			for (i = 2; i <= nr; i++) line = line " " R[i];
			if (line != "") print line;
			print "[Network Data]"
		}
		for (k = 1; k <= 3; k++) {
			f = 1e8 * k; out = sprintf("%.15g", f / sc);
			for (m = 0; m < np * np; m++) {
				# 1.1 の 2 ポートは 11 21 12 22 (列優先)、それ以外は行優先
				if ((ver == 1) && (np == 2)) { i = (m % np) + 1; j = int(m / np) + 1 }
				else { i = int(m / np) + 1; j = (m % np) + 1 }
				mg = 0.02 + (0.02 * i) + (0.05 * j); ph = (20 * i) - (35 * j) + (0.9 * f / 1e6);
				if (fmt == "RI") out = out sprintf(" %.15e %.15e", mg * cos(ph * PI / 180), mg * sin(ph * PI / 180));
				else if (fmt == "MA") out = out sprintf(" %.15e %.12f", mg, ph);
				else out = out sprintf(" %.15f %.12f", 20 * log(mg) / log(10), ph)
			}
			print out
		}
		if (ver == 2) print "[End]"
	}'
}
# sprt <label> <file> <ports> <基準抵抗> : sparam の端子 k-0、port k 0 Zr_k で解いて比べる
sprt() {
	{
		echo "OpenPEEC 1 0"
		echo "title = sparam round trip"
		echo "touchstone = 2"
		pairs=""
		k=1
		while [ "$k" -le "$3" ]; do pairs="$pairs $k 0"; k=$((k + 1)); done
		echo "sparam = $2$pairs"
		k=1
		for z in $4; do echo "port = $k 0 $z"; k=$((k + 1)); done
		echo "frequency = 1e8 3e8 2"
		echo "end"
	} > "$WORK/sp_rt.peec"
	rm -f "$WORK/peec.ts"
	if run sp_rt.peec; then
		awk -v lb="$1" -v np="$3" 'BEGIN { PI = atan2(0, -1) }
		/^\[Network Data\]/ { d = 1; next } /^\[End\]/ { d = 0; next }
		d && !/^!/ { for (i = 1; i <= NF; i++) v[++nv] = $i + 0 }
		END {
			per = 1 + (2 * np * np);
			for (k = 0; (k * per) < nv; k++) {
				f = v[(k * per) + 1];
				for (i = 1; i <= np; i++) for (j = 1; j <= np; j++) {
					mg = 0.02 + (0.02 * i) + (0.05 * j); ph = ((20 * i) - (35 * j) + (0.9 * f / 1e6)) * PI / 180;
					o = (k * per) + 2 + (2 * (((i - 1) * np) + (j - 1)));
					e = sqrt(((v[o] - (mg * cos(ph))) ^ 2) + ((v[o + 1] - (mg * sin(ph))) ^ 2));
					if (!(e <= mx)) mx = e; n++
				}
			}
			ok = (n == 3 * np * np) && (mx <= 1e-9);
			printf "%-24s elems=%d max|dS|=%.3e -> %s (<= 1e-9)\n", lb, n, mx, ok ? "OK" : "NG";
			exit ok ? 0 : 1
		}' "$WORK/peec.ts" || status=1
	else
		printf "%-24s -> NG (run failed)\n" "$1" >&2
		status=1
	fi
}
spgen 2 RI Hz 1 "50" > "$WORK/sp_rt_a.s2p"
sprt "sparam 1.1 2-port RI" sp_rt_a.s2p 2 "50 50"
spgen 2 MA kHz 2 "50 50" > "$WORK/sp_rt_b.ts"
sprt "sparam 2.0 2-port MA" sp_rt_b.ts 2 "50 50"
spgen 3 DB GHz 2 "50 75 100" > "$WORK/sp_rt_c.ts"
sprt "sparam 2.0 3-port DB" sp_rt_c.ts 3 "50 75 100"
spgen 3 RI MHz 1 "75" > "$WORK/sp_rt_d.s3p"
sprt "sparam 1.1 3-port RI" sp_rt_d.s3p 3 "75 75 75"
# (3) 補間 : 2 点の 1 ポート (S11 = 0.2 / 0.6) を端点と中点で
printf '! interpolation test\n# Hz S RI R 50\n1e8 0.2 0\n3e8 0.6 0\n' > "$WORK/sp_int.s1p"
printf 'OpenPEEC 1 0\ntitle = sparam interpolation\nsparam = sp_int.s1p 1 0\nport = 1 0 50\nfrequency = 1e8 3e8 2\nend\n' > "$WORK/sp_int.peec"
run sp_int.peec
awk -F, 'NR > 1 {
	s = 0.2 + (0.4 * (NR - 2) / 2); er = 50 * (1 + s) / (1 - s);
	e = sqrt((($3 - er) ^ 2) + ($4 ^ 2)) / er; if (!(e <= mx)) mx = e; n++
} END {
	ok = (n == 3) && (mx <= 1e-9);
	printf "%-24s freqs=%d max rel err=%.3e -> %s (<= 1e-9)\n", "sparam interpolation", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$csv" || status=1
# (4) tline との一致 : tline-fed dipole の線路 (Z0 = 50、1 ns) を S = [[0, T], [T, 0]]
#     (T = e^{-j 2 pi f td}) のファイルにして、同じ Zin になること (圧縮経路も)
awk 'BEGIN {
	PI = atan2(0, -1); print "# Hz S RI R 50";
	for (k = 0; k <= 12; k++) {
		f = 1.30e8 + (k * 2.5e6); t = 2 * PI * f * 1e-9;
		printf "%.17g 0 0 %.17e %.17e %.17e %.17e 0 0\n", f, cos(t), -sin(t), cos(t), -sin(t)
	}
}' > "$WORK/sp_tl.s2p"
cp "$SRC/dipole_halfwave.peec" "$WORK/"
sed 's/^port = 1 2 50$/port = 10 0 50\ntline = 10 0 1 2 50 1e-9/' "$SRC/dipole_halfwave.peec" > "$WORK/sp_tl_ref.peec"
run sp_tl_ref.peec
cp "$csv" "$WORK/zin_sp_tl_ref.csv"
sed 's/^port = 1 2 50$/port = 10 0 50\nsparam = sp_tl.s2p 10 0 1 2/' "$SRC/dipole_halfwave.peec" > "$WORK/sp_tl.peec"
run sp_tl.peec
cp "$csv" "$WORK/zin_sp_tl.csv"
paste -d, "$WORK/zin_sp_tl_ref.csv" "$WORK/zin_sp_tl.csv" | awk -F, 'NR > 1 {
	e = sqrt((($3 - $10) ^ 2) + (($4 - $11) ^ 2)) / sqrt(($3 * $3) + ($4 * $4)); if (!(e <= mx)) mx = e; n++
} END {
	ok = (n == 13) && (mx <= 1e-9);
	printf "%-24s freqs=%d max rel diff=%.3e -> %s (<= 1e-9)\n", "sparam = tline (dipole)", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
sed 's/^end$/compression = 1\nend/' "$WORK/sp_tl.peec" > "$WORK/sp_tl_c.peec"
run sp_tl_c.peec
paste -d, "$WORK/zin_sp_tl.csv" "$csv" | awk -F, 'NR > 1 {
	e = sqrt((($3 - $10) ^ 2) + (($4 - $11) ^ 2)) / sqrt(($3 * $3) + ($4 * $4)); if (!(e <= mx)) mx = e; n++
} END {
	ok = (n == 13) && (mx <= 1e-12);
	printf "%-24s max rel diff=%.3e -> %s (<= 1e-12)\n", "sparam compress = dense", mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' || status=1
# (5) 拒否 : 範囲外の周波数 / 未知のパラメータの種類 / 拡張子とポート数の不一致 /
#     2.0 の 2 ポートで並びの指定なし / 周波数が増えない / ファイルが無い /
#     不正な [Matrix Format] / spice = 1 との併用
nbad=0
sed 's/^frequency = .*/frequency = 1e8 1.1e9 10/' "$SRC/sparam_line.peec" > "$WORK/sp_bad1.peec"
sed 's/^# MHz S MA/# MHz T MA/' "$SRC/sparam_line.s2p" > "$WORK/sp_y.s2p"
sed 's/^sparam = sparam_line.s2p/sparam = sp_y.s2p/' "$SRC/sparam_line.peec" > "$WORK/sp_bad2.peec"
cp "$SRC/sparam_line.s2p" "$WORK/sp_ext.s3p"
sed 's/^sparam = sparam_line.s2p/sparam = sp_ext.s3p/' "$SRC/sparam_line.peec" > "$WORK/sp_bad3.peec"
sed '/^\[Two-Port Data Order\]/d' "$WORK/sp_rt_b.ts" > "$WORK/sp_noord.ts"
printf 'OpenPEEC 1 0\ntitle = bad\nsparam = sp_noord.ts 1 0 2 0\nport = 1 0 50\nfrequency = 1e8 3e8 2\nend\n' > "$WORK/sp_bad4.peec"
printf '# Hz S RI R 50\n1e8 0.2 0\n1e8 0.6 0\n' > "$WORK/sp_dup.s1p"
sed 's/^sparam = sp_int.s1p/sparam = sp_dup.s1p/' "$WORK/sp_int.peec" > "$WORK/sp_bad5.peec"
sed 's/^sparam = sp_int.s1p/sparam = sp_missing.s1p/' "$WORK/sp_int.peec" > "$WORK/sp_bad6.peec"
sed 's/^\[Network Data\]$/[Matrix Format] Diagonal\n[Network Data]/' "$WORK/sp_rt_c.ts" > "$WORK/sp_lower.ts"
printf 'OpenPEEC 1 0\ntitle = bad\nsparam = sp_lower.ts 1 0 2 0 3 0\nport = 1 0 50\nfrequency = 1e8 3e8 2\nend\n' > "$WORK/sp_bad7.peec"
awk '{print} /^title = /{print "spice = 1"}' "$SRC/sparam_line.peec" > "$WORK/sp_bad8.peec"
for k in 1 2 3 4 5 6 7 8; do
	if (cd "$WORK" && "$PEEC" -n 1 "sp_bad$k.peec" > sp_bad.out 2>&1); then :; else nbad=$((nbad + 1)); fi
done
if [ "$nbad" -eq 8 ]; then
	printf "%-24s -> OK (8/8 invalid inputs rejected)\n" "sparam parser guard"
else
	printf "%-24s -> NG (%d/8 invalid inputs rejected)\n" "sparam parser guard" "$nbad" >&2
	status=1
fi

# (6) Y / Z パラメータ : ts2_star.peec の星形回路 (端子 - 中心 10 / 20 / 30 ohm、
#     中心 - 基準 40 ohm || 10 pF) の閉形式
#       Z_ij = R_i δ_ij + Z0 (Z0 = 1/(1/40 + j w 10 pF))
#       Y_ij = G_i δ_ij - G_i G_j/(G_1 + G_2 + G_3 + Y0) (G_i = 1/R_i、中心節点の消去)
#     を書式・版・行列形式を変えて書き、sparam で読んだ素子を基準抵抗 50 / 75 / 100 の
#     ポートで解いた S (peec.ts) から ts2z で Z を組み直して閉形式と比べる。
#     1.1 は R で規格化 (Z/R、Y R)、2.0 は規格化しない。Lower / Upper は三角だけ書く
# zygen <Y|Z> <RI|MA|DB> <単位> <1|2> <Full|Lower|Upper> <R> : 標準出力へ
zygen() {
	awk -v ty="$1" -v fmt="$2" -v un="$3" -v ver="$4" -v mf="$5" -v rn="$6" 'BEGIN {
		PI = atan2(0, -1); R[1] = 10; R[2] = 20; R[3] = 30;
		sc = (un == "Hz") ? 1 : ((un == "kHz") ? 1e3 : ((un == "MHz") ? 1e6 : 1e9));
		print "! star network (10/20/30 ohm to a centre node, 40 ohm || 10 pF to ground)";
		if (ver == 2) print "[Version] 2.0";
		printf "# %s %s %s R %s\n", un, ty, fmt, rn;
		if (ver == 2) {
			print "[Number of Ports] 3"; print "[Number of Frequencies] 3";
			printf "[Matrix Format] %s\n", mf; print "[Reference] 50 75 100"; print "[Network Data]"
		}
		for (k = 0; k < 3; k++) {
			f = 1e8 + (k * 4.5e8); w = 2 * PI * f;
			# Y0 = 1/40 + j w C0、Z0 = 1/Y0
			y0r = 1 / 40; y0i = w * 10e-12; yy = (y0r * y0r) + (y0i * y0i); z0r = y0r / yy; z0i = -y0i / yy;
			# D = ΣG + Y0、1/D
			dr = (1 / 10) + (1 / 20) + (1 / 30) + y0r; di = y0i; dd = (dr * dr) + (di * di); ir = dr / dd; ii = -di / dd;
			out = sprintf("%.15g", f / sc);
			for (i = 1; i <= 3; i++) for (j = 1; j <= 3; j++) {
				if ((mf == "Lower") && (j > i)) continue;
				if ((mf == "Upper") && (j < i)) continue;
				if (ty == "Z") { pr = z0r + ((i == j) ? R[i] : 0); pi = z0i; nm = (ver == 1) ? (1 / rn) : 1 }
				else { g = 1 / (R[i] * R[j]); pr = ((i == j) ? (1 / R[i]) : 0) - (g * ir); pi = -g * ii; nm = (ver == 1) ? rn : 1 }
				pr *= nm; pi *= nm; mg = sqrt((pr * pr) + (pi * pi)); ph = atan2(pi, pr) * 180 / PI;
				if (fmt == "RI") out = out sprintf(" %.15e %.15e", pr, pi);
				else if (fmt == "MA") out = out sprintf(" %.15e %.12f", mg, ph);
				else out = out sprintf(" %.15f %.12f", 20 * log(mg) / log(10), ph)
			}
			print out
		}
		if (ver == 2) print "[End]"
	}'
}
# zyrun <label> <file> : 3 ポート (50 / 75 / 100 ohm) で解いて ts2z
zyrun() {
	printf 'OpenPEEC 1 0\ntitle = sparam Y/Z\ntouchstone = 2\nsparam = %s 1 0 2 0 3 0\nport = 1 0 50\nport = 2 0 75\nport = 3 0 100\nfrequency = 1e8 1e9 2\nend\n' "$2" > "$WORK/sp_zy.peec"
	rm -f "$WORK/peec.ts"
	if run sp_zy.peec; then
		ts2z "$1" "$WORK/peec.ts" || status=1
	else
		printf "%-24s -> NG (run failed)\n" "$1" >&2
		status=1
	fi
}
zygen Z RI MHz 1 Full 50 > "$WORK/sp_z11.z3p"
zyrun "sparam Z 1.1 (R 50)" sp_z11.z3p
zygen Z MA kHz 2 Lower 50 > "$WORK/sp_z20.ts"
zyrun "sparam Z 2.0 Lower" sp_z20.ts
zygen Y DB GHz 2 Upper 50 > "$WORK/sp_y20.ts"
zyrun "sparam Y 2.0 Upper" sp_y20.ts
zygen Y RI Hz 1 Full 25 > "$WORK/sp_y11.y3p"
zyrun "sparam Y 1.1 (R 25)" sp_y11.y3p
# 規格化の感度 : 1.1 の Z を 2.0 と同じ (規格化なし) に読むと一致しない
zygen Z RI MHz 2 Full 50 | sed 's/^\[Version\] 2.0$//; /^\[/d' > "$WORK/sp_znorm.z3p"
st_save=$status
zyrun "sparam Z (unnormalized)" sp_znorm.z3p > "$WORK/sp_znorm.out" 2>&1
status=$st_save
if grep -q -- '-> OK' "$WORK/sp_znorm.out"; then
	printf "%-24s -> NG (unnormalized Z read as 1.1 still matched)\n" "sparam Z normalization" >&2
	status=1
else
	printf "%-24s -> OK (1.1 Z without normalization rejected by the check)\n" "sparam Z normalization"
fi

# (6b) H / G パラメータ (2 ポート) : 非相反で周波数に依る h / g を選び、教科書の変換式の S と、解いた S
#      (ポート z0 = R = 25 ohm) を比べる。1.1 は R で規格化 (h11 と g22 は Ω、h22 と g11 は S)、2.0 は規格化なし
sphg() {
	awk -v ty="$2" -v ver="$3" -v fn="$WORK/sp_hg.txt" 'BEGIN {
		R = 25; if (ver == 2) print "[Version] 2.0";
		printf "# MHz %s RI R %s\n", ty, R;
		if (ver == 2) print "[Number of Ports] 2\n[Two-Port Data Order] 12_21\n[Number of Frequencies] 3\n[Network Data]";
		for (k = 1; k <= 3; k++) {
			# 規格化した値 (x = 実部、y = 虚部)
			x[1,1] = 0.7; y[1,1] = 0.3 * k; x[1,2] = 0.2; y[1,2] = -0.05 * k; x[2,1] = -2.5 + (0.2 * k); y[2,1] = 0.4; x[2,2] = 0.4; y[2,2] = 0.1 * k;
			o = 100 * k;
			for (m = 0; m < 4; m++) {
				if (ver == 2) {i = int(m / 2) + 1; j = (m % 2) + 1} else {i = (m % 2) + 1; j = int(m / 2) + 1}
				s = ((ver == 1) || (i != j)) ? 1 : ((ty == "H") == (i == 1)) ? R : (1 / R);
				o = o sprintf(" %.15e %.15e", s * x[i,j], s * y[i,j])
			}
			print o;
			ar = x[1,1]; ai = y[1,1]; dr = x[2,2]; di = y[2,2];
			pr = (x[1,2] * x[2,1]) - (y[1,2] * y[2,1]); pi = (x[1,2] * y[2,1]) + (y[1,2] * x[2,1]);
			er = ((ar + 1) * (dr + 1)) - (ai * di) - pr; ei = ((ar + 1) * di) + (ai * (dr + 1)) - pi;
			# h : S11 = ((h11 - 1)(h22 + 1) - h12 h21)/Δ、S12 = 2 h12/Δ、S21 = -2 h21/Δ、S22 = ((1 + h11)(1 - h22) + h12 h21)/Δ
			# g : S11 と S22 は符号が逆、S12 と S21 も符号が逆
			q = (ty == "H") ? 1 : -1;
			nr[1] = q * (((ar - 1) * (dr + 1)) - (ai * di) - pr); ni[1] = q * (((ar - 1) * di) + (ai * (dr + 1)) - pi);
			nr[2] = -2 * q * x[2,1]; ni[2] = -2 * q * y[2,1]; nr[3] = 2 * q * x[1,2]; ni[3] = 2 * q * y[1,2];
			nr[4] = q * (((1 + ar) * (1 - dr)) + (ai * di) + pr); ni[4] = q * ((ai * (1 - dr)) - ((1 + ar) * di) + pi);
			g = (er * er) + (ei * ei); printf "%.10g\n", 1e8 * k > fn;
			for (m = 1; m <= 4; m++) printf "%.15e\n%.15e\n", ((nr[m] * er) + (ni[m] * ei)) / g, ((ni[m] * er) - (nr[m] * ei)) / g > fn
		}
		if (ver == 2) print "[End]"
	}' > "$WORK/$1"
	printf 'OpenPEEC 1 0\ntitle = sparam H/G\nsparam = %s 1 0 2 0\nport = 1 0 25\nport = 2 0 25\nfrequency = 1e8 3e8 2\nend\n' "$1" > "$WORK/sp_hg.peec"
	run sp_hg.peec
	mtlnum "$WORK/peec.s2p" | paste -d' ' - "$WORK/sp_hg.txt" | awk -v lb="sparam $2 $3.x" '{d = $1 - $2; if (d < 0) d = -d; if (NR % 9 == 1) d /= $2; if (!(d <= mx)) mx = d}
		END {ok = (NR == 27) && (mx <= 5e-9); printf "%-24s values=%d max|dS|=%.3e -> %s (<= 5e-9)\n", lb, NR, mx, ok ? "OK" : "NG"; exit ok ? 0 : 1}' || status=1
}
sphg sp_hg.h2p H 1
sphg sp_hh.ts H 2
sphg sp_gg.g2p G 1
sphg sp_gh.ts G 2
# (6c) 混合モードのファイル (2.0 の [Mixed-Mode Order]) : 単端の RI / Full のファイルを組み替えて書き、読んだ素子の
#      S / Z / Y が元の単端の値に戻ること (対の向き、並び、単端のポートの混在)
# spmm <file> <S|Z|Y> <並び...> : 標準出力へ。行・列の変換は S = 1/√2、Z = V の定義、Y = I の定義
spmm() {
	spmf="$1"; spmt="$2"; shift 2
	awk -v ty="$spmt" -v ord="$*" 'BEGIN {
		np = split(ord, o, " ");
		for (i = 1; i <= np; i++) {
			c = substr(o[i], 1, 1); split(substr(o[i], 2), q, ","); if (c == "S") {T[i,q[1]] = 1; continue}
			u = (ty == "S") ? sqrt(0.5) : (((c == "D") == (ty == "Z")) ? 1 : 0.5); T[i,q[1]] = u; T[i,q[2]] = (c == "D") ? -u : u
		}
	}
	/^\[Network Data\]/ {print "[Mixed-Mode Order] " ord; print; dat = 1; next}
	/^\[End\]/ {dat = 0}
	!dat {print; next}
	{
		out = $1;
		for (i = 1; i <= np; i++) for (j = 1; j <= np; j++) {
			x = y = 0;
			for (m = 1; m <= np; m++) for (n = 1; n <= np; n++) {t = T[i,m] * T[j,n]; e = (2 * (((m - 1) * np) + n - 1)) + 2; x += t * $e; y += t * $(e + 1)}
			out = out sprintf(" %.15e %.15e", x, y)
		}
		print out
	}' "$spmf"
}
spgen 5 RI Hz 2 "50 75 50 100 75" > "$WORK/sp_mm0.ts"
spmm "$WORK/sp_mm0.ts" S D5,2 S4 C1,3 C5,2 D1,3 > "$WORK/sp_mm1.ts"
sprt "sparam mixed-mode S" sp_mm1.ts 5 "50 75 50 100 75"
zygen Z RI MHz 2 Full 50 > "$WORK/sp_mm2.ts"
spmm "$WORK/sp_mm2.ts" Z C3,1 S2 D3,1 > "$WORK/sp_mm3.ts"
zyrun "sparam mixed-mode Z" sp_mm3.ts
zygen Y RI MHz 2 Full 50 > "$WORK/sp_mm4.ts"
spmm "$WORK/sp_mm4.ts" Y D1,2 C1,2 S3 > "$WORK/sp_mm5.ts"
zyrun "sparam mixed-mode Y" sp_mm5.ts
# (6d) 拒否 : 対の基準抵抗が違う S、D だけの対、同じポートが 2 回、D と C の対が食い違う、H の 3 ポート / 混合モード
nbad=0
sed 's/^\[Reference\] 50$/[Reference] 60/' "$WORK/sp_mm1.ts" > "$WORK/sp_mmb1.ts"
sed 's/^\(\[Mixed-Mode Order\]\).*/\1 D5,2 S4 C1,3 D5,2 D1,3/' "$WORK/sp_mm1.ts" > "$WORK/sp_mmb2.ts"
sed 's/^\(\[Mixed-Mode Order\]\).*/\1 D5,2 S4 C1,3 C5,2 S1/' "$WORK/sp_mm1.ts" > "$WORK/sp_mmb3.ts"
sed 's/^\(\[Mixed-Mode Order\]\).*/\1 D5,2 S4 C1,2 C5,3 D1,3/' "$WORK/sp_mm1.ts" > "$WORK/sp_mmb4.ts"
sed 's/ S RI / H RI /; /^\[Mixed-Mode/d' "$WORK/sp_mm1.ts" > "$WORK/sp_mmb5.ts"
sed 's/^\[Network Data\]/[Mixed-Mode Order] D1,2 C1,2\n&/' "$WORK/sp_hh.ts" > "$WORK/sp_mmb6.ts"
for k in 1 2 3 4 5 6; do
	t="1 0 2 0 3 0 4 0 5 0"
	[ "$k" = 6 ] && t="1 0 2 0"
	printf 'OpenPEEC 1 0\ntitle = bad\nsparam = sp_mmb%d.ts %s\nport = 1 0 50\nfrequency = 1e8 3e8 2\nend\n' "$k" "$t" > "$WORK/sp_mmb.peec"
	if (cd "$WORK" && "$PEEC" -n 1 sp_mmb.peec > sp_bad.out 2>&1); then :; else grep -q '\(H / G\|mixed-mode\|Mixed-Mode\)' "$WORK/sp_bad.out" && nbad=$((nbad + 1)); fi
done
if [ "$nbad" -eq 6 ]; then
	printf "%-24s -> OK (6/6 invalid files rejected)\n" "sparam H/G/mixed guard"
else
	printf "%-24s -> NG (%d/6 invalid files rejected)\n" "sparam H/G/mixed guard" "$nbad" >&2
	status=1
fi

echo "--- passivity / reciprocity (passivity = 1)"
# (bq) passivity_line.peec の先頭コメント。期待値はすべて閉形式
# (1) 整合した 3 dB 線路 : sigma_max = 10^(-3/20)
cp "$SRC/passivity_line.peec" "$WORK/"
run passivity_line.peec
awk -F, 'NR > 1 {
	e = $2 - (10 ^ (-3 / 20)); if (e < 0) e = -e; if (!(e <= mx)) mx = e;
	if (!($3 <= ax)) ax = $3; n++
} END {
	ok = (n == 10) && (mx <= 1e-12) && (ax <= 1e-12);
	printf "%-24s freqs=%d max|ds|=%.3e asym=%.3e -> %s (<= 1e-12)\n", "passivity 3dB line", n, mx, ax, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/passivity.csv" || status=1
grep -q '^passivity : .* -> passive$' "$log" || { printf "%-24s -> NG (log does not say passive)\n" "passivity 3dB line log" >&2; status=1; }
# (2) 無損失線路 (ユニタリ) : sigma_max = 1
cp "$SRC/sparam_line.s2p" "$WORK/"
sed 's/^end$/passivity = 1\nport = 2 0 50\nend/' "$SRC/sparam_line.peec" > "$WORK/pv_lossless.peec"
run pv_lossless.peec
awk -F, 'NR > 1 { e = $2 - 1; if (e < 0) e = -e; if (!(e <= mx)) mx = e; n++ } END {
	ok = (n == 10) && (mx <= 1e-9);
	printf "%-24s freqs=%d max|sigma-1|=%.3e -> %s (<= 1e-9)\n", "passivity lossless", n, mx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/passivity.csv" || status=1
# (3) 増幅器 S = [[0, 0], [2, 0]] : sigma_max = 2、非対称性 1、NOT passive
printf '# Hz S RI R 50\n1e8 0 0 2 0 0 0 0 0\n3e8 0 0 2 0 0 0 0 0\n' > "$WORK/pv_amp.s2p"
printf 'OpenPEEC 1 0\ntitle = amplifier\npassivity = 1\nsparam = pv_amp.s2p 1 0 2 0\nport = 1 0 50\nport = 2 0 50\nfrequency = 1e8 3e8 2\nend\n' > "$WORK/pv_amp.peec"
(cd "$WORK" && "$PEEC" -n 2 pv_amp.peec > pv_amp.out)
awk -F, 'NR > 1 { e = $2 - 2; if (e < 0) e = -e; if (!(e <= mx)) mx = e; d = $3 - 1; if (d < 0) d = -d; if (!(d <= dx)) dx = d; n++ } END {
	ok = (n == 3) && (mx <= 1e-12) && (dx <= 1e-12);
	printf "%-24s freqs=%d max|sigma-2|=%.3e max|asym-1|=%.3e -> %s (<= 1e-12)\n", "passivity amplifier", n, mx, dx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/passivity.csv" || status=1
if grep -q 'NOT passive' "$log" && grep -q 'warning : S is not passive at 3 frequencies' "$WORK/pv_amp.out"; then
	printf "%-24s -> OK (log and console flag 3/3 frequencies)\n" "passivity violation"
else
	printf "%-24s -> NG (violation not reported)\n" "passivity violation" >&2
	status=1
fi
# (4) 一般の非相反な 2 ポート : 2x2 の閉形式 sigma_max^2 = (T + sqrt(T^2 - 4|det S|^2))/2
spgen 2 RI Hz 1 "50" > "$WORK/pv_gen.s2p"
printf 'OpenPEEC 1 0\ntitle = general 2-port\npassivity = 1\nsparam = pv_gen.s2p 1 0 2 0\nport = 1 0 50\nport = 2 0 50\nfrequency = 1e8 3e8 2\nend\n' > "$WORK/pv_gen.peec"
run pv_gen.peec
awk -F, 'BEGIN { PI = atan2(0, -1) } NR > 1 {
	f = $1 + 0;
	for (i = 1; i <= 2; i++) for (j = 1; j <= 2; j++) {
		mg = 0.02 + (0.02 * i) + (0.05 * j); ph = ((20 * i) - (35 * j) + (0.9 * f / 1e6)) * PI / 180;
		R[i, j] = mg * cos(ph); I[i, j] = mg * sin(ph)
	}
	t = 0; mxs = 0;
	for (i = 1; i <= 2; i++) for (j = 1; j <= 2; j++) { a2 = (R[i, j] ^ 2) + (I[i, j] ^ 2); t += a2; if (sqrt(a2) > mxs) mxs = sqrt(a2) }
	# det S = S11 S22 - S12 S21
	dr = (R[1, 1] * R[2, 2]) - (I[1, 1] * I[2, 2]) - ((R[1, 2] * R[2, 1]) - (I[1, 2] * I[2, 1]));
	di = (R[1, 1] * I[2, 2]) + (I[1, 1] * R[2, 2]) - ((R[1, 2] * I[2, 1]) + (I[1, 2] * R[2, 1]));
	sv = sqrt((t + sqrt((t * t) - (4 * ((dr * dr) + (di * di))))) / 2);
	as = sqrt(((R[1, 2] - R[2, 1]) ^ 2) + ((I[1, 2] - I[2, 1]) ^ 2)) / mxs;
	e = $2 - sv; if (e < 0) e = -e; if (!(e <= mx)) mx = e;
	d = $3 - as; if (d < 0) d = -d; if (!(d <= dx)) dx = d; n++
} END {
	ok = (n == 3) && (mx <= 1e-9) && (dx <= 1e-6);
	printf "%-24s freqs=%d max|ds|=%.3e max|dasym|=%.3e -> %s (<= 1e-9 / 1e-6)\n", "passivity 2x2 closed", n, mx, dx, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/passivity.csv" || status=1
# (5) PEEC の多ポート (地板上の 4 ポート) : 受動かつ相反
sed 's/^end$/passivity = 1\nend/' "$SRC/mm_twinline.peec" > "$WORK/pv_twin.peec"
run pv_twin.peec
awk -F, 'NR > 1 { if (!($2 <= mx)) mx = $2; if (!($3 <= ax)) ax = $3; n++ } END {
	ok = (n > 0) && (mx <= 1 + 1e-9) && (ax <= 1e-12);
	printf "%-24s freqs=%d max sigma=%.10f asym=%.3e -> %s (<= 1 / 1e-12)\n", "passivity PEEC 4-port", n, mx, ax, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/passivity.csv" || status=1
# (6) 既定で無効、passivity = 2 は拒否
rm -f "$WORK/passivity.csv"
sed '/^passivity = /d' "$SRC/passivity_line.peec" > "$WORK/pv_off.peec"
run pv_off.peec
sed 's/^passivity = 1$/passivity = 2/' "$SRC/passivity_line.peec" > "$WORK/pv_bad.peec"
if [ ! -f "$WORK/passivity.csv" ] && ! (cd "$WORK" && "$PEEC" -n 1 pv_bad.peec > pv_bad.out 2>&1); then
	printf "%-24s -> OK (no passivity.csv without the key, passivity = 2 rejected)\n" "passivity default/guard"
else
	printf "%-24s -> NG\n" "passivity default/guard" >&2
	status=1
fi

echo "--- rational approximation (vectfit)"
# (br) vectfit_pi.peec の先頭コメント。期待値はすべて閉形式
# vfload : vfit.csv を読む awk の共通部 (極 P、留数 R[i,j,n]、定数項 D / E)
VFLOAD='$1 == "pole" { np++; PR[$4] = $5 + 0; PI_[$4] = $6 + 0 }
$1 == "residue" { RR[$2, $3, $4] = $5 + 0; RI[$2, $3, $4] = $6 + 0 }
$1 == "d" { D[$2, $3] = $5 + 0 }
$1 == "e" { E[$2, $3] = $5 + 0 }
function near(re, im,   n, b, bd, dd) { b = 0; bd = -1; for (n = 1; n <= np; n++) { dd = ((PR[n] - re) ^ 2) + ((PI_[n] - im) ^ 2); if ((bd < 0) || (dd < bd)) { bd = dd; b = n } } return b }
function ab(x) { return (x < 0) ? -x : x }'
# (1) π 型回路の S、3 極
cp "$SRC/vectfit_pi.peec" "$WORK/"
run vectfit_pi.peec
awk -F, "$VFLOAD"'
END {
	z0 = 50; C = 10e-12; L = 100e-9; PI = atan2(0, -1);
	# 極 : pe = -1/(z0 C)、po = (-1 ± j)/(2 z0 C)
	er[1] = -1 / (z0 * C); ei[1] = 0;
	er[2] = -1 / (2 * z0 * C); ei[2] = 1 / (2 * z0 * C);
	er[3] = er[2]; ei[3] = -ei[2];
	mp = 0; mr = 0; md = 0;
	for (k = 1; k <= 3; k++) {
		n = near(er[k], ei[k]); idx[k] = n;
		e = sqrt(((PR[n] - er[k]) ^ 2) + ((PI_[n] - ei[k]) ^ 2)) / sqrt((er[k] ^ 2) + (ei[k] ^ 2));
		if (!(e <= mp)) mp = e;
	}
	# 留数 : Se は pe に 2/(z0 C)、So は po に po/(j z0 C Im po) = (Im po - j Re po)/(z0 C Im po)
	for (i = 1; i <= 2; i++) for (j = 1; j <= 2; j++) {
		sg = (i == j) ? 1 : -1;
		x[1] = 0.5 * 2 / (z0 * C); y[1] = 0;
		for (k = 2; k <= 3; k++) { x[k] = sg * 0.5 * (ei[k] / (z0 * C * ei[k])); y[k] = sg * 0.5 * (-er[k] / (z0 * C * ei[k])) }
		for (k = 1; k <= 3; k++) {
			n = idx[k]; e = sqrt(((RR[i, j, n] - x[k]) ^ 2) + ((RI[i, j, n] - y[k]) ^ 2)) / 2e9;
			if (!(e <= mr)) mr = e;
		}
		e = ab(D[i, j] - ((i == j) ? -1 : 0)); if (!(e <= md)) md = e;
		e = ab(E[i, j]); if (!(e <= md)) md = e;
	}
	# モデルを 41 周波数で閉形式の S と比べる
	mm = 0; nf = 0;
	for (q = 0; q <= 40; q++) {
		f = 1e6 * (1000 ^ (q / 40)); w = 2 * PI * f;
		# Se = (1 - j w z0 C)/(1 + j w z0 C)
		a = w * z0 * C; ser = (1 - a * a) / (1 + a * a); sei = -2 * a / (1 + a * a);
		# So = (1 - z0 Yo)/(1 + z0 Yo)、z0 Yo = j b、b = z0 (w C - 2/(w L))
		b = z0 * ((w * C) - (2 / (w * L))); sor = (1 - b * b) / (1 + b * b); soi = -2 * b / (1 + b * b);
		for (i = 1; i <= 2; i++) for (j = 1; j <= 2; j++) {
			sg = (i == j) ? 1 : -1;
			xr = 0.5 * (ser + sg * sor); xi = 0.5 * (sei + sg * soi);
			mr_ = D[i, j]; mi_ = w * E[i, j];
			for (n = 1; n <= np; n++) {
				# r / (j w - p)
				dr = -PR[n]; di = w - PI_[n]; dd = (dr * dr) + (di * di);
				mr_ += ((RR[i, j, n] * dr) + (RI[i, j, n] * di)) / dd;
				mi_ += ((RI[i, j, n] * dr) - (RR[i, j, n] * di)) / dd;
			}
			e = sqrt(((mr_ - xr) ^ 2) + ((mi_ - xi) ^ 2)); if (!(e <= mm)) mm = e;
		}
		nf++;
	}
	ok = (np == 3) && (nf == 41) && (mp <= 1e-9) && (mr <= 1e-9) && (md <= 1e-9) && (mm <= 1e-9);
	printf "%-24s poles=%d pole=%.2e residue=%.2e d=%.2e model=%.2e -> %s (<= 1e-9)\n", "vectfit pi S", np, mp, mr, md, mm, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/vfit.csv" || status=1
# (2) 同じ回路の Y、1 極 : Y11 = sC + 1/(sL)、Y21 = -1/(sL)
sed 's/^vectfit = 3$/vectfit = 1 Y/' "$SRC/vectfit_pi.peec" > "$WORK/vf_piy.peec"
run vf_piy.peec
awk -F, "$VFLOAD"'
END {
	C = 10e-12; L = 100e-9; me = 0;
	for (i = 1; i <= 2; i++) for (j = 1; j <= 2; j++) {
		sg = (i == j) ? 1 : -1;
		e = sqrt(((RR[i, j, 1] - sg / L) ^ 2) + (RI[i, j, 1] ^ 2)) * L; if (!(e <= me)) me = e;
		e = ((i == j) ? ab(E[i, j] - C) : ab(E[i, j])) / C; if (!(e <= me)) me = e;
		e = ab(D[i, j]); if (!(e <= me)) me = e;
	}
	p = sqrt((PR[1] ^ 2) + (PI_[1] ^ 2));
	ok = (np == 1) && (p <= 1) && (me <= 1e-9);
	printf "%-24s |pole|=%.2e rad/s max rel=%.2e -> %s (<= 1 / 1e-9)\n", "vectfit pi Y", p, me, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/vfit.csv" || status=1
# (3) 過減衰の直列 RLC の S、2 極 (実の極 2 個)
sed 's/^frequency.*/vectfit = 2\nfrequency = 1e5 1e8 100 log/' "$SRC/rlc_series.peec" > "$WORK/vf_rlc.peec"
run vf_rlc.peec
awk -F, "$VFLOAD"'
END {
	R = 50; L = 1e-6; C = 1e-9; z0 = 50;
	b = (R + z0) / L; c = 1 / (L * C); dq = sqrt((b * b) - (4 * c));
	p[1] = (-b + dq) / 2; p[2] = (-b - dq) / 2; me = 0;
	for (k = 1; k <= 2; k++) {
		n = near(p[k], 0); o = 3 - k;
		r = -(2 * z0 / L) * p[k] / (p[k] - p[o]);
		e = sqrt(((PR[n] - p[k]) ^ 2) + (PI_[n] ^ 2)) / ab(p[k]); if (!(e <= me)) me = e;
		e = sqrt(((RR[1, 1, n] - r) ^ 2) + (RI[1, 1, n] ^ 2)) / ab(r); if (!(e <= me)) me = e;
	}
	e = ab(D[1, 1] - 1); if (!(e <= me)) me = e;
	ok = (np == 2) && (me <= 1e-9);
	printf "%-24s poles=%.6e %.6e max rel=%.2e -> %s (<= 1e-9)\n", "vectfit RLC S real", PR[1], PR[2], me, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/vfit.csv" || status=1
# (4) 同じ直列 RLC の Z、1 極 : Z = R + sL + 1/(sC)
sed 's/^frequency.*/vectfit = 1 Z\nfrequency = 1e5 1e8 100 log/' "$SRC/rlc_series.peec" > "$WORK/vf_rlcz.peec"
run vf_rlcz.peec
awk -F, "$VFLOAD"'
END {
	R = 50; L = 1e-6; C = 1e-9;
	e1 = sqrt(((RR[1, 1, 1] - 1 / C) ^ 2) + (RI[1, 1, 1] ^ 2)) * C;
	e2 = ab(D[1, 1] - R) / R; e3 = ab(E[1, 1] - L) / L;
	me = e1; if (e2 > me) me = e2; if (e3 > me) me = e3;
	p = sqrt((PR[1] ^ 2) + (PI_[1] ^ 2));
	ok = (np == 1) && (p <= 1) && (me <= 1e-9) && (me == me);
	printf "%-24s |pole|=%.2e 1/C,R,L max rel=%.2e -> %s (<= 1 / 1e-9)\n", "vectfit RLC Z", p, me, ok ? "OK" : "NG";
	exit ok ? 0 : 1
}' "$WORK/vfit.csv" || status=1
# (5) PEEC の構造 : 半波長ダイポール付近の S を 12 極で
sed -e 's/^frequency.*/frequency = 1e7 4e8 100/' -e 's/^end$/vectfit = 12\nend/' "$SRC/dipole_full.peec" > "$WORK/vf_dip.peec"
run vf_dip.peec
awk -F, '$1 == "pole" { n++; if (!($5 < 0)) u++ } END {
	ok = (n == 12) && (u == 0); printf "%-24s poles=%d unstable=%d -> %s\n", "vectfit PEEC poles", n, u, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' "$WORK/vfit.csv" || status=1
vfrel="$(sed -n 's/^vectfit : S, 12 poles, .*(relative \([^)]*\)).*/\1/p' "$log")"
awk -v r="$vfrel" 'BEGIN {
	ok = (r != "") && (r + 0 <= 1e-5); printf "%-24s relative rms=%s -> %s (<= 1e-5)\n", "vectfit PEEC rms", r, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' || status=1
# (6) 既定で無効、不正な入力は拒否
rm -f "$WORK/vfit.csv"
sed '/^vectfit = /d' "$SRC/vectfit_pi.peec" > "$WORK/vf_off.peec"
run vf_off.peec
vfbad=0
for v in "vectfit = 0" "vectfit = 3 H" "vectfit = 3 S 0" "vectfit = 300"; do
	sed "s/^vectfit = 3\$/$v/" "$SRC/vectfit_pi.peec" > "$WORK/vf_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 vf_bad.peec > vf_bad.out 2>&1) && vfbad=1
done
sed -e 's/^vectfit = 3$/vectfit = 10/' -e 's/^frequency.*/frequency = 1e6 1e9 10 log/' "$SRC/vectfit_pi.peec" > "$WORK/vf_bad.peec"
(cd "$WORK" && "$PEEC" -n 1 vf_bad.peec > vf_bad.out 2>&1) && vfbad=1
grep -q 'need at least 12 frequencies' "$WORK/vf_bad.out" || vfbad=1
printf 'OpenPEEC 1 0\ntitle = singular Z\nresistor = 1 0 50\nport = 1 0 50\nport = 1 0 50\nvectfit = 1 Y\nfrequency = 1e6 1e7 5\nend\n' > "$WORK/vf_bad.peec"
(cd "$WORK" && "$PEEC" -n 1 vf_bad.peec > vf_bad.out 2>&1) && vfbad=1
grep -q 'Z is singular' "$WORK/vf_bad.out" || vfbad=1
if [ ! -f "$WORK/vfit.csv" ] && [ "$vfbad" = 0 ]; then
	printf "%-24s -> OK (no vfit.csv without the key, 6 invalid inputs rejected)\n" "vectfit default/guard"
else
	printf "%-24s -> NG\n" "vectfit default/guard" >&2
	status=1
fi

echo "--- rational macromodel netlist (vfspice = 1)"
# (bs) vectfit_pi.peec の先頭コメント (7) - (11)。vfit.cir を awk の節点解析で解く
# cirz <cir> <zin.csv> <label> <tol> <点数> : サブサーキットの R / L / C 行だけから節点
#      アドミタンス行列を作り、各ポートに 1 A を注入した Zin を zin.csv と比べる。
#      未知の行・重複した素子名は失敗。内部節点を先に消去する (端子は最後)
cirz() {
	awk -v lb="$3" -v tol="$4" -v want="$5" '
	FNR == NR {
		if ($1 ~ /^\*/) next;
		if ($1 == ".subckt") { np = NF - 3; for (i = 1; i <= np; i++) term[$(i + 2)] = i; ref = $NF; next }
		if ($1 == ".ends") { ended = 1; next }
		t = substr($1, 1, 1);
		if (((t != "R") && (t != "L") && (t != "C")) || (NF != 4) || ($1 in seen)) bad = 1;
		seen[$1] = 1; ne++; ty[ne] = t; na[ne] = $2; nb[ne] = $3; va[ne] = $4 + 0;
		for (q = 2; q <= 3; q++) if (($q != ref) && !($q in term) && !($q in id)) id[$q] = ++ni;
		next
	}
	FNR == 1 {
		n = ni + np; id[ref] = 0;
		for (s in term) id[s] = ni + term[s];
		split($0, junk, ","); next
	}
	{
		split($0, c, ","); port = c[1] + 0; f = c[2]; w = 8 * atan2(1, 1) * f;
		split("", A); split("", B);
		for (e = 1; e <= ne; e++) {
			gr = 0; gi = 0;
			if (ty[e] == "R") gr = 1 / va[e]; else if (ty[e] == "L") gi = -1 / (w * va[e]); else gi = w * va[e];
			a = id[na[e]]; b = id[nb[e]];
			if (a) { A[a, a] += gr; B[a, a] += gi }
			if (b) { A[b, b] += gr; B[b, b] += gi }
			if (a && b) { A[a, b] -= gr; B[a, b] -= gi; A[b, a] -= gr; B[b, a] -= gi }
		}
		for (i = 1; i <= n; i++) { xr[i] = 0; xi[i] = 0 }
		xr[ni + port] = 1;
		for (k = 1; k < n; k++) {
			dd = (A[k, k] ^ 2) + (B[k, k] ^ 2); m = 0;
			for (j = k + 1; j <= n; j++) if ((k, j) in A) col[++m] = j;
			for (i = k + 1; i <= n; i++) if ((i, k) in A) {
				fr = ((A[i, k] * A[k, k]) + (B[i, k] * B[k, k])) / dd; fi = ((B[i, k] * A[k, k]) - (A[i, k] * B[k, k])) / dd;
				for (q = 1; q <= m; q++) {
					j = col[q];
					A[i, j] -= (fr * A[k, j]) - (fi * B[k, j]); B[i, j] -= (fr * B[k, j]) + (fi * A[k, j]);
				}
				tr = xr[k]; ti = xi[k]; xr[i] -= (fr * tr) - (fi * ti); xi[i] -= (fr * ti) + (fi * tr);
			}
		}
		for (i = n; i >= ni + 1; i--) {
			tr = xr[i]; ti = xi[i];
			for (j = i + 1; j <= n; j++) if ((i, j) in A) { tr -= (A[i, j] * xr[j]) - (B[i, j] * xi[j]); ti -= (A[i, j] * xi[j]) + (B[i, j] * xr[j]) }
			dd = (A[i, i] ^ 2) + (B[i, i] ^ 2);
			xr[i] = ((tr * A[i, i]) + (ti * B[i, i])) / dd; xi[i] = ((ti * A[i, i]) - (tr * B[i, i])) / dd;
		}
		er = sqrt(((xr[ni + port] - c[3]) ^ 2) + ((xi[ni + port] - c[4]) ^ 2)) / sqrt((c[3] ^ 2) + (c[4] ^ 2));
		if (!(er <= mx)) mx = er; rows++
	}
	END {
		ok = !bad && ended && (rows == want) && (mx <= tol);
		printf "%-24s elements=%d rows=%d max|dZ/Z|=%.2e -> %s (<= %g)\n", lb, ne, rows, mx, ok ? "OK" : "NG", tol;
		exit ok ? 0 : 1
	}' "$1" "$2" || status=1
}
# (7) 直列 RLC の Y、2 極 : 共役対の枝が元の L / R / C そのものになる
sed 's/^frequency.*/vectfit = 2 Y\nvfspice = 1\nfrequency = 1e5 1e8 100 log/' "$SRC/rlc_series.peec" > "$WORK/vs_rlc.peec"
run vs_rlc.peec
awk 'function rel(a, b) { a = (a - b) / b; return (a < 0) ? -a : a }
/^L/ { nl++; me = rel($4, 1e-6) } /^R1_0/ { nr++; e = rel($4, 50); if (!(e <= me)) me = e }
/^C1/ { nc++; e = rel($4, 1e-9); if (!(e <= me)) me = e } /^CE|^RD/ { nx++ }
/^RP/ { v = ($4 < 0) ? -$4 : $4; if (v < 1e9) nx++ } END {
	ok = (nl == 1) && (nr == 1) && (nc == 1) && (nx == 0) && (me <= 1e-9);
	printf "%-24s L/R/C max rel=%.2e -> %s (<= 1e-9)\n", "vfspice RLC elements", me, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' "$WORK/vfit.cir" || status=1
# (8) pi 型回路 : 直列枝 L、並列枝 C だけになり、Zin が元の回路と一致
sed 's/^vectfit = 3$/vectfit = 1 Y\nvfspice = 1/' "$SRC/vectfit_pi.peec" > "$WORK/vs_pi.peec"
run vs_pi.peec
awk 'function rel(a, b) { a = (a - b) / b; return (a < 0) ? -a : a }
/^L1_2/ { n++; e = rel($4, 100e-9); if (!(e <= me)) me = e } /^CE[12]_0/ { n++; e = rel($4, 10e-12); if (!(e <= me)) me = e }
/^RD/ { n = -99 } END {
	ok = (n == 3) && (me <= 1e-9);
	printf "%-24s L/C/C max rel=%.2e -> %s (<= 1e-9)\n", "vfspice pi elements", me, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' "$WORK/vfit.cir" || status=1
# (9) 遅延ありの半波長ダイポール (準静的な peec.cir では書けない)、14 極
sed -e 's/^frequency.*/frequency = 5e7 8e8 60/' -e 's/^end$/vectfit = 14 Y\nvfspice = 1\nend/' "$SRC/dipole_halfwave.peec" > "$WORK/vs_dip.peec"
run vs_dip.peec
cirz "$WORK/vfit.cir" "$csv" "vfspice retarded dipole" 1e-6 61
# (10) 地板上の 4 ポート (端子間の枝 6 本 + 基準への枝 4 本)、10 極
sed -e 's/^frequency.*/frequency = 1e8 1e9 14/' -e 's/^end$/vectfit = 10 Y\nvfspice = 1\nend/' "$SRC/mm_twinline.peec" > "$WORK/vs_twin.peec"
run vs_twin.peec
cirz "$WORK/vfit.cir" "$csv" "vfspice 4-port" 1e-6 60
# (11) 既定で無効、書けない入力は拒否
rm -f "$WORK/vfit.cir"
sed 's/^vfspice = 1$/vfspice = 0/' "$WORK/vs_pi.peec" > "$WORK/vs_off.peec"
run vs_off.peec
vsbad=0
vsrej() {
	(cd "$WORK" && "$PEEC" -n 1 vs_bad.peec > vs_bad.out 2>&1) && vsbad=1
	grep -q "$1" "$WORK/vs_bad.out" || vsbad=1
}
sed 's/^vectfit = 1 Y$/vectfit = 3 S/' "$WORK/vs_pi.peec" > "$WORK/vs_bad.peec"; vsrej 'requires vectfit'
sed '/^vectfit = /d' "$WORK/vs_pi.peec" > "$WORK/vs_bad.peec"; vsrej 'requires vectfit'
sed 's/^vfspice = 1$/vfspice = 2/' "$WORK/vs_pi.peec" > "$WORK/vs_bad.peec"; vsrej 'invalid vfspice'
sed 's/^port = 2 0 50$/port = 2 1 50/' "$WORK/vs_pi.peec" > "$WORK/vs_bad.peec"; vsrej 'share the negative node'
printf '# Hz S RI R 50\n1e8 0 0 2 0 0 0 0 0\n3e8 0 0 2 0 0 0 0 0\n' > "$WORK/vs_amp.s2p"
printf 'OpenPEEC 1 0\ntitle = amplifier\nsparam = vs_amp.s2p 1 0 2 0\nport = 1 0 50\nport = 2 0 50\nvectfit = 1 Y\nvfspice = 1\nfrequency = 1e8 3e8 4\nend\n' > "$WORK/vs_bad.peec"; vsrej 'not reciprocal'
if [ ! -f "$WORK/vfit.cir" ] && [ "$vsbad" = 0 ]; then
	printf "%-24s -> OK (no vfit.cir without the key, 5 invalid inputs rejected)\n" "vfspice default/guard"
else
	printf "%-24s -> NG\n" "vfspice default/guard" >&2
	status=1
fi

echo "--- passivity of the rational model (vfpassive)"
# (bt) vectfit_pi.peec の先頭コメント (12) - (16)
# vpfile <1|2 ポート> : Y の偶モード g0 - gp 2 al s/(s^2 + 2 al s + w0^2)、奇モード 0.03 S
#      (1 ポートは偶モードだけ)。w0 = 2 pi 417 MHz は掃引点 (100 MHz + 40 MHz k) の間にある
vpfile() {
	awk -v two="$1" 'BEGIN {
		pi = atan2(0, -1); print "# Hz Y RI R 1";
		for (k = 0; k <= 20; k++) {
			f = 1e8 + (k * 4e7); w = 2 * pi * f; w0 = 2 * pi * 4.17e8; al = 2 * pi * 5e7;
			ni = 2 * al * w; dr = (w0 * w0) - (w * w); d = (dr * dr) + (ni * ni);
			er = 0.01 - (0.015 * ni * ni / d); ei = -0.015 * ni * dr / d;
			a = (er + 0.03) / 2; b = ei / 2; c = (er - 0.03) / 2;
			if (two == 2) printf "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", f, a, b, c, b, c, b, a, b;
			else printf "%.17g %.17g %.17g\n", f, er, ei
		}
	}'
}
vpfile 1 > "$WORK/vp_1.y1p"
vpfile 2 > "$WORK/vp_2.y2p"
printf 'OpenPEEC 1 0\ntitle = negative conductance\nsparam = vp_1.y1p 1 0\nport = 1 0 50\nvectfit = 2 Y\nvfpassive = 1\nfrequency = 1e8 9e8 20\nend\n' > "$WORK/vp_1.peec"
printf 'OpenPEEC 1 0\ntitle = negative conductance, even mode\nsparam = vp_2.y2p 1 0 2 0\nport = 1 0 50\nport = 2 0 50\nvectfit = 2 Y\nvfpassive = 1\nfrequency = 1e8 9e8 20\nend\n' > "$WORK/vp_2.peec"
# vpmin <label> : 最小値 g0 - gp = -5 mS と、その周波数 417 MHz
vpmin() {
	sed -n 's/^vfpassive : min eigenvalue of Re Y = \([^ ]*\) S at \([^ ]*\) Hz.* -> \(.*\)$/\1 \2 \3/p' "$log" | awk -v lb="$1" '{
		e = ($1 / -0.005) - 1; if (e < 0) e = -e; d = ($2 / 4.17e8) - 1; if (d < 0) d = -d; n++; np = ($3 == "NOT")
	} END {
		ok = (n == 1) && np && (e <= 1e-6) && (d <= 1e-4);
		printf "%-24s dG/G=%.2e df/f=%.2e -> %s (<= 1e-6 / 1e-4)\n", lb, e, d, ok ? "OK" : "NG"; exit ok ? 0 : 1
	}' || status=1
}
# (12) (13) 掃引点の間にある違反の最小値 (1 ポートと、2 ポートの偶モード)
run vp_1.peec
vpmin "vfpassive worst 1-port"
run vp_2.peec
vpmin "vfpassive worst 2-port"
# psd <vfit.csv> <tol> : CSV のモデルの Re Y + tol が半正定値かを 1e5 - 1e13 Hz と極の
#      周辺で Cholesky 分解で調べ、破れた点数を出す
psd() {
	awk -F, -v tol="$2" '$1 == "pole" { np++; a[np] = $5 + 0; b[np] = $6 + 0 }
	$1 == "residue" { r[$2, $3, $4] = $5 + 0; q[$2, $3, $4] = $6 + 0; if ($2 > n) n = $2 + 0 }
	$1 == "d" { d[$2, $3] = $5 + 0 }
	function test(w,   i, j, k, t, dd, u) {
		for (i = 1; i <= n; i++) for (j = 1; j <= i; j++) {
			t = d[i, j] + ((i == j) ? tol : 0);
			for (k = 1; k <= np; k++) { dd = (a[k] ^ 2) + ((w - b[k]) ^ 2); t += ((-r[i, j, k] * a[k]) + (q[i, j, k] * (w - b[k]))) / dd }
			for (k = 1; k < j; k++) t -= L[i, k] * L[j, k];
			if (i == j) { if (!(t >= 0)) { bad++; return } L[i, i] = sqrt(t) }
			else L[i, j] = (L[j, j] > 0) ? (t / L[j, j]) : 0;
		}
	}
	END {
		pi = atan2(0, -1); test(0);
		for (s = 0; s <= 1600; s++) test(2 * pi * 1e5 * (10 ^ (s / 200)));
		for (k0 = 1; k0 <= np; k0++) if (b[k0] >= 0) for (s = -20; s <= 20; s++) { w = b[k0] + (s * a[k0] / 5); if (w >= 0) test(w) }
		printf "%d\n", bad
	}' "$1"
}
# (14) 地板上の 4 ポート : 受動化の前は帯域外で非受動、後は全周波数で受動。帯域内の変化は小さい
sed -e 's/^frequency.*/frequency = 1e8 1e9 40/' -e 's/^end$/vectfit = 10 Y\nvfspice = 1\nend/' "$SRC/mm_twinline.peec" > "$WORK/vp_t0.peec"
run vp_t0.peec
vpb0="$(psd "$WORK/vfit.csv" 0)"
sed 's/^vfspice = 1$/vfspice = 1\nvfpassive = 2/' "$WORK/vp_t0.peec" > "$WORK/vp_t2.peec"
run vp_t2.peec
vpb2="$(psd "$WORK/vfit.csv" 0)"
vpch="$(sed -n 's/^vfpassive : enforced .* in the band = \([^ ]*\) of .*/\1/p' "$log")"
awk -v b0="$vpb0" -v b2="$vpb2" -v c="$vpch" 'BEGIN {
	ok = (b0 > 0) && (b2 == "0") && (c != "") && (c + 0 <= 1e-5);
	printf "%-24s violations=%d -> %d, band change=%s -> %s (0, <= 1e-5)\n", "vfpassive 4-port", b0, b2, c, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' || status=1
# (15) 受動化した netlist の Zin も掃引値と一致する
cirz "$WORK/vfit.cir" "$csv" "vfpassive 4-port Zin" 2e-4 164
# (16) 既定では何も変えない、受動なモデルはそのまま、不正な入力は拒否
sed 's/^vectfit = 3$/vectfit = 1 Y\nvfpassive = 1/' "$SRC/vectfit_pi.peec" > "$WORK/vp_pi.peec"
run vp_pi.peec
vpbad=0
grep -q '^vfpassive : .* -> passive$' "$log" || vpbad=1
cp "$WORK/vfit.csv" "$WORK/vp_pi.csv"
sed '/^vfpassive = /d' "$WORK/vp_pi.peec" > "$WORK/vp_off.peec"
run vp_off.peec
cmp -s "$WORK/vfit.csv" "$WORK/vp_pi.csv" || vpbad=1
grep -q '^vfpassive' "$log" && vpbad=1
(cd "$WORK" && "$PEEC" -n 1 vp_1.peec > vp_1.out)
grep -q 'warning : the rational model of Y is not passive' "$WORK/vp_1.out" || vpbad=1
for v in 's/^vfpassive = 1$/vfpassive = 3/' 's/^vfpassive = 1$/vfpassive = -1/' '/^vectfit = /d'; do
	sed "$v" "$WORK/vp_pi.peec" > "$WORK/vp_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 vp_bad.peec > vp_bad.out 2>&1) && vpbad=1
	grep -q 'vfpassive' "$WORK/vp_bad.out" || vpbad=1
done
if [ "$vpbad" = 0 ]; then
	printf "%-24s -> OK (passive model kept, warning shown, 3 invalid inputs rejected)\n" "vfpassive default/guard"
else
	printf "%-24s -> NG\n" "vfpassive default/guard" >&2
	status=1
fi

echo "--- passivity of the rational model of S (vfpassive, vectfit = N S)"
# (bw) vectfit_pi.peec の先頭コメント (26) - (30)
# vqfile <1|2 ポート> : Se = 0.3 + 0.75 2 al s/(s^2 + 2 al s + w0^2)、So = 0.3。2 ポートは
#      偶奇モードで組んだ対称行列に左から回転 (30 度) を掛ける (特異値は同じで、非相反になる)
vqfile() {
	awk -v two="$1" 'BEGIN {
		pi = atan2(0, -1); print "# Hz S RI R 50"; c = cos(pi / 6); q = sin(pi / 6);
		for (k = 0; k <= 20; k++) {
			f = 1e8 + (k * 4e7); w = 2 * pi * f; w0 = 2 * pi * 4.17e8; al = 2 * pi * 5e7;
			ni = 2 * al * w; dr = (w0 * w0) - (w * w); d = (dr * dr) + (ni * ni);
			er = 0.3 + (0.75 * ni * ni / d); ei = 0.75 * ni * dr / d;
			ar = (er + 0.3) / 2; ai = ei / 2; br = (er - 0.3) / 2; bi = ei / 2;
			if (two == 2) printf "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", f, (c * ar) - (q * br), (c * ai) - (q * bi), (q * ar) + (c * br), (q * ai) + (c * bi), (c * br) - (q * ar), (c * bi) - (q * ai), (q * br) + (c * ar), (q * bi) + (c * ai);
			else printf "%.17g %.17g %.17g\n", f, er, ei
		}
	}'
}
vqfile 1 > "$WORK/vq_1.s1p"
vqfile 2 > "$WORK/vq_2.s2p"
printf 'OpenPEEC 1 0\ntitle = active reflection\nsparam = vq_1.s1p 1 0\nport = 1 0 50\nvectfit = 2 S\nvfpassive = 1\nfrequency = 1e8 9e8 20\nend\n' > "$WORK/vq_1.peec"
printf 'OpenPEEC 1 0\ntitle = active non-reciprocal 2-port\nsparam = vq_2.s2p 1 0 2 0\nport = 1 0 50\nport = 2 0 50\nvectfit = 2 S\nvfpassive = 1\nfrequency = 1e8 9e8 20\nend\n' > "$WORK/vq_2.peec"
# vqmax <label> : 最大特異値 0.3 + 0.75 = 1.05 と、その周波数 417 MHz
vqmax() {
	sed -n 's/^vfpassive : max singular value of S = \([^ ]*\) at \([^ ]*\) Hz -> \(.*\)$/\1 \2 \3/p' "$log" | awk -v lb="$1" '{
		e = $1 - 1.05; if (e < 0) e = -e; d = ($2 / 4.17e8) - 1; if (d < 0) d = -d; n++; np = ($3 == "NOT")
	} END {
		ok = (n == 1) && np && (e <= 1e-6) && (d <= 1e-4);
		printf "%-24s dS=%.2e df/f=%.2e -> %s (<= 1e-6 / 1e-4)\n", lb, e, d, ok ? "OK" : "NG"; exit ok ? 0 : 1
	}' || status=1
}
# (26) (27) 掃引点の間にある最大特異値
run vq_1.peec
vqmax "vfpassive S worst 1-port"
run vq_2.peec
vqmax "vfpassive S worst 2-port"
# bnd <vfit.csv> : CSV のモデルの I - S^H S が半正定値かを psd と同じ点で複素 Cholesky
#      分解で調べ、破れた点数を出す
bnd() {
	awk -F, '$1 == "pole" { np++; a[np] = $5 + 0; b[np] = $6 + 0 }
	$1 == "residue" { r[$2, $3, $4] = $5 + 0; q[$2, $3, $4] = $6 + 0; if ($2 > n) n = $2 + 0 }
	$1 == "d" { d[$2, $3] = $5 + 0 }
	function test(w,   i, j, k, t, u, dd, x, y) {
		for (k = 1; k <= np; k++) { dd = (a[k] ^ 2) + ((w - b[k]) ^ 2); pr[k] = -a[k] / dd; pi_[k] = -(w - b[k]) / dd }
		for (i = 1; i <= n; i++) for (j = 1; j <= n; j++) {
			x = d[i, j]; y = 0;
			for (k = 1; k <= np; k++) { x += (r[i, j, k] * pr[k]) - (q[i, j, k] * pi_[k]); y += (r[i, j, k] * pi_[k]) + (q[i, j, k] * pr[k]) }
			sr[i, j] = x; si[i, j] = y
		}
		for (i = 1; i <= n; i++) for (j = 1; j <= i; j++) {
			t = (i == j) ? 1 : 0; u = 0;
			for (k = 1; k <= n; k++) { t -= (sr[k, i] * sr[k, j]) + (si[k, i] * si[k, j]); u -= (sr[k, i] * si[k, j]) - (si[k, i] * sr[k, j]) }
			for (k = 1; k < j; k++) { t -= (Lr[i, k] * Lr[j, k]) + (Li[i, k] * Li[j, k]); u -= (Li[i, k] * Lr[j, k]) - (Lr[i, k] * Li[j, k]) }
			if (i == j) { if (!(t >= 0)) { bad++; return } Lr[i, i] = sqrt(t); Li[i, i] = 0 }
			else { Lr[i, j] = (Lr[j, j] > 0) ? (t / Lr[j, j]) : 0; Li[i, j] = (Lr[j, j] > 0) ? (u / Lr[j, j]) : 0 }
		}
	}
	END {
		pi = atan2(0, -1); test(0);
		for (s = 0; s <= 1600; s++) test(2 * pi * 1e5 * (10 ^ (s / 200)));
		for (k0 = 1; k0 <= np; k0++) if (b[k0] >= 0) for (s = -20; s <= 20; s++) { w = b[k0] + (s * a[k0] / 5); if (w >= 0) test(w) }
		printf "%d\n", bad
	}' "$1"
}
# vqenf <label> <before.peec> <変化の下限> <上限> : vfpassive = 1 と 2 の違反の点数と帯域内の変化
vqenf() {
	run "$2.peec"
	vqb1="$(bnd "$WORK/vfit.csv")"
	sed 's/^vfpassive = 1$/vfpassive = 2/' "$WORK/$2.peec" > "$WORK/$2e.peec"
	run "$2e.peec"
	vqb2="$(bnd "$WORK/vfit.csv")"
	vqch="$(sed -n 's/^vfpassive : enforced .* in the band = \([^ ]*\) of .*/\1/p' "$log")"
	awk -v lb="$1" -v b0="$vqb1" -v b2="$vqb2" -v c="$vqch" -v lo="$3" -v hi="$4" 'BEGIN {
		ok = (b0 > 0) && (b2 == "0") && (c != "") && (c + 0 >= lo) && (c + 0 <= hi);
		printf "%-24s violations=%d -> %d, band change=%s -> %s (0, %g - %g)\n", lb, b0, b2, c, ok ? "OK" : "NG"  , lo, hi; exit ok ? 0 : 1
	}' || status=1
}
# (28) 非相反な 2 ポートの受動化
vqenf "vfpassive S non-recip." vq_2 0.01 0.05
# (29) 地板上の 4 ポート : 帯域外の違反だけを直す
sed -e 's/^frequency.*/frequency = 1e8 1e9 40/' -e 's/^end$/vectfit = 10 S\nvfpassive = 1\nend/' "$SRC/mm_twinline.peec" > "$WORK/vq_t.peec"
vqenf "vfpassive S 4-port" vq_t 0 1e-5
# (30) 無損失の pi 型 (全周波数で特異値 = 1) は受動と判定し、検査だけなら何も変えない
sed 's/^vectfit = 3$/vectfit = 3\nvfpassive = 1/' "$SRC/vectfit_pi.peec" > "$WORK/vq_pi.peec"
run vq_pi.peec
vqbad=0
grep -q '^vfpassive : max singular value of S = \(1\.0000000\|0\.9999999\)[0-9]* .* -> passive$' "$log" || vqbad=1
cp "$WORK/vfit.csv" "$WORK/vq_pi.csv"
run vectfit_pi.peec
cmp -s "$WORK/vfit.csv" "$WORK/vq_pi.csv" || vqbad=1
(cd "$WORK" && "$PEEC" -n 1 vq_1.peec > vq_1.out)
grep -q 'warning : the rational model of S is not passive' "$WORK/vq_1.out" || vqbad=1
if [ "$vqbad" = 0 ]; then
	printf "%-24s -> OK (lossless model passive and kept, warning shown)\n" "vfpassive S lossless"
else
	printf "%-24s -> NG\n" "vfpassive S lossless" >&2
	status=1
fi

echo "--- passivity of the rational model of Z (vfpassive, vectfit = N Z)"
# (bx) vectfit_pi.peec の先頭コメント (31) - (36)
# (31) (32) の Z は (12) (13) の Y (mS) を ohm に読み替えた双対
awk '/^#/ { print "# Hz Z RI R 1"; next } { printf "%s", $1; for (i = 2; i <= NF; i++) printf " %.17g", 1000 * $i; print "" }' "$WORK/vp_1.y1p" > "$WORK/vz_1.z1p"
awk '/^#/ { print "# Hz Z RI R 1"; next } { printf "%s", $1; for (i = 2; i <= NF; i++) printf " %.17g", 1000 * $i; print "" }' "$WORK/vp_2.y2p" > "$WORK/vz_2.z2p"
sed -e 's/vp_1\.y1p/vz_1.z1p/' -e 's/^vectfit = 2 Y$/vectfit = 2 Z/' "$WORK/vp_1.peec" > "$WORK/vz_1.peec"
sed -e 's/vp_2\.y2p/vz_2.z2p/' -e 's/^vectfit = 2 Y$/vectfit = 2 Z/' "$WORK/vp_2.peec" > "$WORK/vz_2.peec"
vzmin() {
	sed -n 's/^vfpassive : min eigenvalue of Re Z = \([^ ]*\) ohm at \([^ ]*\) Hz.* -> \(.*\)$/\1 \2 \3/p' "$log" | awk -v lb="$1" '{
		e = ($1 / -5) - 1; if (e < 0) e = -e; d = ($2 / 4.17e8) - 1; if (d < 0) d = -d; n++; np = ($3 == "NOT")
	} END {
		ok = (n == 1) && np && (e <= 1e-6) && (d <= 1e-4);
		printf "%-24s dR/R=%.2e df/f=%.2e -> %s (<= 1e-6 / 1e-4)\n", lb, e, d, ok ? "OK" : "NG"; exit ok ? 0 : 1
	}' || status=1
}
run vz_1.peec
vzmin "vfpassive Z worst 1-port"
run vz_2.peec
vzmin "vfpassive Z worst 2-port"
# (33) 負のインダクタンス : Re Z は正でも e = -1 nH で非受動。受動化後は e >= 0
awk 'BEGIN { pi = atan2(0, -1); print "# Hz Z RI R 1"; for (k = 0; k <= 20; k++) { f = 1e8 + (k * 4e7); w = 2 * pi * f; w0 = 2 * pi * 4.17e8; al = 2 * pi * 5e7;
	ni = 2 * al * w; dr = (w0 * w0) - (w * w); d = (dr * dr) + (ni * ni); printf "%.17g %.17g %.17g\n", f, 10 + (5 * ni * ni / d), (5 * ni * dr / d) - (w * 1e-9) } }' > "$WORK/vz_e.z1p"
printf 'OpenPEEC 1 0\ntitle = negative inductance\nsparam = vz_e.z1p 1 0\nport = 1 0 50\nvectfit = 2 Z\nvfpassive = 1\nfrequency = 1e8 9e8 20\nend\n' > "$WORK/vz_e.peec"
run vz_e.peec
vze1="$(sed -n 's/^vfpassive : min .* eigenvalue of e = \([^ ]*\) H -> NOT passive$/\1/p' "$log")"
sed 's/^vfpassive = 1$/vfpassive = 2/' "$WORK/vz_e.peec" > "$WORK/vz_e2.peec"
run vz_e2.peec
vze2="$(awk -F, '$1 == "e" { print $5 }' "$WORK/vfit.csv")"
vzb="$(psd "$WORK/vfit.csv" 0)"
awk -v e1="$vze1" -v e2="$vze2" -v b="$vzb" 'BEGIN {
	r = (e1 / -1e-9) - 1; if (r < 0) r = -r;
	ok = (e1 != "") && (r <= 1e-6) && (e2 != "") && (e2 + 0 >= 0) && (b == "0");
	printf "%-24s de/e=%.2e, e -> %s, violations=%s -> %s (<= 1e-6, >= 0, 0)\n", "vfpassive Z negative L", r, e2, b, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' || status=1
# (34) 半波長ダイポール : 当てはめの e が負になる。e と留数を同時に動かせば帯域内はほとんど変わらない
sed -e 's/^frequency.*/frequency = 5e7 8e8 60/' -e 's/^end$/vectfit = 10 Z\nvfpassive = 1\nend/' "$SRC/dipole_halfwave.peec" > "$WORK/vz_d.peec"
run vz_d.peec
vze1="$(awk -F, '$1 == "e" { print $5 }' "$WORK/vfit.csv")"
sed 's/^vfpassive = 1$/vfpassive = 2/' "$WORK/vz_d.peec" > "$WORK/vz_d2.peec"
run vz_d2.peec
vze2="$(awk -F, '$1 == "e" { print $5 }' "$WORK/vfit.csv")"
vzb="$(psd "$WORK/vfit.csv" 0)"
vzc="$(sed -n 's/^vfpassive : enforced .* in the band = \([^ ]*\) of .*/\1/p' "$log")"
awk -v e1="$vze1" -v e2="$vze2" -v b="$vzb" -v c="$vzc" 'BEGIN {
	ok = (e1 + 0 < 0) && (e2 != "") && (e2 + 0 >= 0) && (b == "0") && (c != "") && (c + 0 <= 1e-4);
	printf "%-24s e=%.2e -> %.2e, violations=%s, band change=%s -> %s (< 0 -> >= 0, 0, <= 1e-4)\n", "vfpassive Z dipole", e1, e2, b, c, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' || status=1
# (35) 地板上の 4 ポート : 受動化後の Re Z を (14) と同じ独立な Cholesky 分解で判定
sed -e 's/^vfspice = 1$/vfpassive = 1/' -e 's/^vectfit = 10 Y$/vectfit = 10 Z/' "$WORK/vp_t0.peec" > "$WORK/vz_t.peec"
run vz_t.peec
vzb0="$(psd "$WORK/vfit.csv" 0)"
sed 's/^vfpassive = 1$/vfpassive = 2/' "$WORK/vz_t.peec" > "$WORK/vz_t2.peec"
run vz_t2.peec
vzb2="$(psd "$WORK/vfit.csv" 0)"
vzc="$(sed -n 's/^vfpassive : enforced .* in the band = \([^ ]*\) of .*/\1/p' "$log")"
awk -v b0="$vzb0" -v b2="$vzb2" -v c="$vzc" 'BEGIN {
	ok = (b0 > 0) && (b2 == "0") && (c != "") && (c + 0 <= 1e-5);
	printf "%-24s violations=%d -> %d, band change=%s -> %s (0, <= 1e-5)\n", "vfpassive Z 4-port", b0, b2, c, ok ? "OK" : "NG"; exit ok ? 0 : 1
}' || status=1
# (36) 直列 RLC (s = 0 の極を持つ) は受動で、検査だけなら vfit.csv は同じ。非相反な Z は拒否
printf 'OpenPEEC 1 0\ntitle = series RLC\nresistor = 1 2 1\ninductor = L1 2 3 100e-9\ncapacitor = 3 0 10e-12\nport = 1 0 50\nvectfit = 1 Z\nvfpassive = 1\nfrequency = 1e7 5e8 40\nend\n' > "$WORK/vz_rlc.peec"
run vz_rlc.peec
vzbad=0
sed -n 's/^vfpassive : min eigenvalue of Re Z = \([^ ]*\) ohm .* -> passive$/\1/p' "$log" | awk '{ n++; d = $1 - 1 } END { exit ((n == 1) && (d <= 1e-6) && (d >= -1e-6)) ? 0 : 1 }' || vzbad=1
cp "$WORK/vfit.csv" "$WORK/vz_rlc.csv"
sed '/^vfpassive = /d' "$WORK/vz_rlc.peec" > "$WORK/vz_off.peec"
run vz_off.peec
cmp -s "$WORK/vfit.csv" "$WORK/vz_rlc.csv" || vzbad=1
printf '# Hz Z RI R 1\n1e8 5 0 2 0 0 0 5 0\n3e8 5 0 2 0 0 0 5 0\n' > "$WORK/vz_nr.z2p"
printf 'OpenPEEC 1 0\ntitle = non-reciprocal\nsparam = vz_nr.z2p 1 0 2 0\nport = 1 0 50\nport = 2 0 50\nvectfit = 1 Z\nvfpassive = 1\nfrequency = 1e8 3e8 4\nend\n' > "$WORK/vz_nr.peec"
(cd "$WORK" && "$PEEC" -n 1 vz_nr.peec > vz_nr.out 2>&1) && vzbad=1
grep -q 'vfpassive : Z is not reciprocal' "$WORK/vz_nr.out" || vzbad=1
if [ "$vzbad" = 0 ]; then
	printf "%-24s -> OK (series RLC : 1 ohm, passive and kept; non-reciprocal Z rejected)\n" "vfpassive Z RLC/guard"
else
	printf "%-24s -> NG\n" "vfpassive Z RLC/guard" >&2
	status=1
fi

echo "--- time response of the rational model (vftran)"
# (bu) vectfit_pi.peec の先頭コメント (17) - (21)
# vtchk <label> <行数> <tol> <awk の期待値関数の定義 want(type, i, j, t)> : vftran.csv と閉形式の最大差
vtchk() {
	awk -F, "$4"'
	function abs(v) { return (v < 0) ? -v : v }
	NR > 1 { v = want($1, $2, $3, $4 + 0); n++; a = abs(v); if (a > pk[$1]) pk[$1] = a; d = abs($5 - v); if (!(d <= mx[$1])) mx[$1] = d }
	END {
		for (q in pk) { e = mx[q] / pk[q]; if (!(e <= w)) w = e; c++ }
		ok = (n == '"$2"') && (c == 2) && (w <= '"$3"');
		printf "%-24s rows=%d max|dy|/peak=%.2e -> %s (<= %s)\n", "'"$1"'", n, w, ok ? "OK" : "NG", "'"$3"'"; exit ok ? 0 : 1
	}' "$WORK/vftran.csv" || status=1
}
# (17) Q = 100 の直列 RLC の Y、ステップ。1/df = 20 ns の 25 倍の 500 ns まで
printf 'OpenPEEC 1 0\ntitle = high-Q series RLC\nresistor = 1 2 1\ninductor = L1 2 3 100e-9\ncapacitor = 3 0 10e-12\nport = 1 0 50\nvectfit = 2 Y\nvftran = 500e-9 5000 2e-9\nfrequency = 5e7 1e9 19\nend\n' > "$WORK/vt_rlc.peec"
run vt_rlc.peec
vtchk "vftran RLC Q=100 Y" 10002 1e-6 '
	function g(t,  al, w) { if (t <= 0) return 0; al = 5e6; w = sqrt(1e18 - (al * al)); return (10e-12 / 2e-9) * (1 - (exp(-al * t) * (cos(w * t) + ((al / w) * sin(w * t))))) }
	function want(y, i, j, t) { return (y == "X") ? ((t < 2e-9) ? (t / 2e-9) : 1) : (g(t) - g(t - 2e-9)) }'
# (18) R1 + L1 + (R2 // C2) の Z、台形波 (立上り 1 ns、平坦部 5 ns、立下り 2 ns)。
#      区切りの時刻 1、6、8 ns を標本 (30.1/1003 ns 刻み) に重ねず、e x'(t) の跳びの丸めを避ける
printf 'OpenPEEC 1 0\ntitle = R-L-RC\nresistor = 1 2 10\ninductor = L1 2 3 5e-9\nresistor = 3 0 100\ncapacitor = 3 0 20e-12\nport = 1 0 50\nvectfit = 1 Z\nvftran = 30.1e-9 1003 1e-9 5e-9 2e-9\nfrequency = 1e7 2e9 100\nend\n' > "$WORK/vt_rc.peec"
run vt_rc.peec
vtchk "vftran R-L-RC Z pulse" 2008 1e-6 '
	function r(t,  tau) { if (t <= 0) return 0; tau = 2e-9; return 100 * (t - (tau * (1 - exp(-t / tau)))) }
	function u(t) { return (t > 0) ? t : 0 }
	function h(t) { return (t >= 0) ? 1 : 0 }
	function want(y, i, j, t,  x, s) {
		x = ((u(t) - u(t - 1e-9)) / 1e-9) - ((u(t - 6e-9) - u(t - 8e-9)) / 2e-9);
		if (y == "X") return x;
		s = ((h(t) - h(t - 1e-9)) / 1e-9) - ((h(t - 6e-9) - h(t - 8e-9)) / 2e-9);
		return (10 * x) + (5e-9 * s) + ((r(t) - r(t - 1e-9)) / 1e-9) - ((r(t - 6e-9) - r(t - 8e-9)) / 2e-9)
	}'
# (19) LC の pi 型回路の S 4 成分 (実の極 + 共役対、非対角とポート番号)
sed 's/^vectfit = 3$/vectfit = 3 S\nvftran = 10e-9 1000 1e-9/' "$SRC/vectfit_pi.peec" > "$WORK/vt_pi.peec"
run vt_pi.peec
vtchk "vftran pi S" 5005 1e-6 '
	function re(t) { return (t <= 0) ? 0 : (t - (0.5e-9 * (1 - exp(-t / 0.5e-9)))) }
	function co(t) { return (t <= 0) ? 0 : (1e-9 * (1 - (exp(-1e9 * t) * (cos(1e9 * t) + sin(1e9 * t))))) }
	function want(y, i, j, t,  x, p, q) {
		x = (t < 1e-9) ? (t / 1e-9) : 1;
		if (y == "X") return x;
		p = (re(t) - re(t - 1e-9)) / 1e-9; q = (co(t) - co(t - 1e-9)) / 1e-9;
		return (i == j) ? (p + q - x) : (p - q)
	}'
# (20) 遅延・容量ありの半波長ダイポールの S11 : 同じ掃引値 (peec.s1p) から awk で組んだ
#      周期 1/df の台形波列の応答と比べる。モデルを経由しない別経路
sed -e 's/^frequency = .*/frequency = 1e7 1.5e9 149/' -e 's/^end$/vectfit = 30 S\nvftran = 100e-9 400 2e-9 6e-9\nend/' "$SRC/dipole_halfwave.peec" > "$WORK/vt_dip.peec"
run vt_dip.peec
awk 'function sinc(z) { return (z == 0) ? 1 : (sin(z) / z) }
	FNR == NR { if ($1 + 0 > 0) { n++; f[n] = $1 * mul; re[n] = $2; im[n] = $3 } else if ($1 == "#") mul = ($2 == "GHZ" || $2 == "GHz") ? 1e9 : (($2 == "MHz") ? 1e6 : 1); next }
	FNR == 1 { split("", c); pi = atan2(0, -1); df = f[1];
		# 台形波 (立上り・立下り tr、平坦部 w) のスペクトル (w + tr) sinc sinc e^{-j w tc}
		tr = 2e-9; w = 6e-9; tc = tr + (w / 2);
		for (k = 1; k <= n; k++) { a = (w + tr) * sinc(pi * f[k] * tr) * sinc(pi * f[k] * (w + tr)); p = -2 * pi * f[k] * tc; xr[k] = a * cos(p); xi[k] = a * sin(p) }
		next }
	{ split($0, q, ","); if (q[1] != "S") next;
		t = q[4]; s = ((2 * re[1]) - re[2]) * (w + tr);
		for (k = 1; k <= n; k++) { p = 2 * pi * f[k] * t; s += 2 * ((((re[k] * xr[k]) - (im[k] * xi[k])) * cos(p)) - (((re[k] * xi[k]) + (im[k] * xr[k])) * sin(p))) }
		d = (df * s) - q[5]; if (d < 0) d = -d; if (!(d <= mx)) { mx = d; at = t } m++; v = (q[5] < 0) ? -q[5] : q[5]; if (v > pk) pk = v }
	END { ok = (m == 401) && (n == 150) && (mx <= 0.016 * pk); printf "%-24s n=%d rows=%d max|dy|/peak=%.4f (t = %.3e) -> %s (<= 0.016)\n", "vftran PEEC dipole", n, m, mx / pk, at, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' "$WORK/peec.s1p" "$WORK/vftran.csv" || status=1
# (21b) 折れ線の表と繰り返し。R // C (100 ohm、20 pF、tau = 2 ns) の Z と (17) (18) の回路
#   (17) (18) と同じ波形を表で与える (共役対の極、d と e)
printf 'time[ns] value\n0 0\n2;1 # ramp, then hold\n' > "$WORK/vt_ramp.txt"
sed 's/^vftran = .*/vftran = 500e-9 5000 table vt_ramp.txt ns/' "$WORK/vt_rlc.peec" > "$WORK/vt_t1.peec"
run vt_t1.peec
vtchk "vftran table RLC" 10002 1e-6 '
	function g(t,  al, w) { if (t <= 0) return 0; al = 5e6; w = sqrt(1e18 - (al * al)); return (10e-12 / 2e-9) * (1 - (exp(-al * t) * (cos(w * t) + ((al / w) * sin(w * t))))) }
	function want(y, i, j, t) { return (y == "X") ? ((t < 2e-9) ? (t / 2e-9) : 1) : (g(t) - g(t - 2e-9)) }'
#   台形波のクロック (vftran_clock.peec、12 周期) を R1 + L1 + (R2 // C2) に : 閉形式の重ね合わせ
cp "$SRC/vftran_clock.peec" "$WORK/vt_t2.peec"
run vt_t2.peec
vtchk "vftran clock" 4008 1e-6 '
	function r(t,  tau) { if (t <= 0) return 0; tau = 2e-9; return 100 * (t - (tau * (1 - exp(-t / tau)))) }
	function u(t) { return (t > 0) ? t : 0 }
	function h(t) { return (t >= 0) ? 1 : 0 }
	function want(y, i, j, t,  x, s, z, k, q) {
		x = 0; s = 0; z = 0;
		for (k = 0; k < 12; k++) {
			q = t - (k * 9e-9);
			x += ((u(q) - u(q - 1e-9)) / 1e-9) - ((u(q - 3.5e-9) - u(q - 5e-9)) / 1.5e-9);
			s += ((h(q) - h(q - 1e-9)) / 1e-9) - ((h(q - 3.5e-9) - h(q - 5e-9)) / 1.5e-9);
			z += ((r(q) - r(q - 1e-9)) / 1e-9) - ((r(q - 3.5e-9) - r(q - 5e-9)) / 1.5e-9)
		}
		return (y == "X") ? x : ((10 * x) + (5e-9 * s) + z)
	}'
#   x = 1 - cos(2 pi 50 MHz t) を 1 周期 2000 点の表で、1 周期ごとに繰り返す : 滑らかな波形の厳密解 (折れ線の誤差は (w dt)^2/8 = 1.2e-6)
awk 'BEGIN { p = 8 * atan2(1, 1); for (k = 0; k <= 2000; k++) printf "%.12e %.15e\n", k * 0.01, (k == 2000) ? 0 : (1 - cos(p * k / 2000)) }' > "$WORK/vt_sin.txt"
printf 'OpenPEEC 1 0\ntitle = R // C\nresistor = 1 0 100\ncapacitor = 1 0 20e-12\nport = 1 0 50\nvectfit = 1 Z\nvftran = 200e-9 1999 table vt_sin.txt ns repeat 20e-9\nfrequency = 1e7 2e9 100\nend\n' > "$WORK/vt_t3.peec"
run vt_t3.peec
vtchk "vftran table sine" 4000 3e-6 '
	function want(y, i, j, t,  w, k, e) { w = 1e8 * 4 * atan2(1, 1); if (y == "X") return 1 - cos(w * t); k = w * 2e-9; e = exp(-t / 2e-9);
		return 100 * (1 - e - ((cos(w * t) + (k * sin(w * t)) - e) / (1 + (k * k)))) }'
# (21) 既定では作らない、帯域を超える立上りの警告、不正な入力は拒否
rm -f "$WORK/vftran.csv"
vtbad=0
sed '/^vftran = /d' "$WORK/vt_rlc.peec" > "$WORK/vt_off.peec"
run vt_off.peec
[ -e "$WORK/vftran.csv" ] && vtbad=1
sed 's/^vftran = .*/vftran = 1e-8 10 1e-10/' "$WORK/vt_rlc.peec" > "$WORK/vt_fast.peec"
(cd "$WORK" && "$PEEC" -n 1 vt_fast.peec > vt_fast.out)
grep -q 'warning : vftran' "$WORK/vt_fast.out" || vtbad=1
for v in 's/^vectfit = .*//' 's/^vftran = .*/vftran = 1e-8 10/' 's/^vftran = .*/vftran = 0 10 1e-9/' 's/^vftran = .*/vftran = 1e-8 0 1e-9/' 's/^vftran = .*/vftran = 1e-8 10 0/' 's/^vftran = .*/vftran = 1e-8 10 1e-9 -1/' 's/^vftran = .*/vftran = 1e-8 10 1e-9 0 0/'; do
	sed "$v" "$WORK/vt_rlc.peec" > "$WORK/vt_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 vt_bad.peec > vt_bad.out 2>&1) && vtbad=1
	grep -q 'vftran' "$WORK/vt_bad.out" || vtbad=1
done
# 折れ線の表 : vtt <表の内容> <vftran の 5 語目から後の追加> <メッセージ>
vtt() {
	printf "$1" > "$WORK/vt_tab.txt"
	sed "s/^vftran = .*/vftran = 1e-8 10 table vt_tab.txt $2/" "$WORK/vt_rlc.peec" > "$WORK/vt_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 vt_bad.peec > vt_bad.out 2>&1) && vtbad=1
	grep -q "vftran.*$3" "$WORK/vt_bad.out" || vtbad=1
}
vtt '0 0\n1 1\n' 'min' ''
vtt '0 0\n1 1\n' 'ns repeat 0' ''
vtt '0 0\n1 1\n' 'ns repeat 5e-9' 'must end at 0'
vtt '0 0\n1 1\n6 0\n' 'ns repeat 5e-9' 'longer'
vtt '0 0\n1e-9 1\n2e-9 0\n' 'ns repeat 1e-16' 'too many'
vtt '0 0.5\n1 1\n' 'ns' 'line 1 : the first value must be 0'
vtt '0 0\n1 1\n1 0\n' 'ns' 'line 3 : times'
vtt '%% x\n-1 0\n1 1\n' 'ns' 'line 2 : times'
vtt '0 0 0\n1 1\n' 'ns' 'line 1 : two columns'
vtt '0 0\n1O 1\n' 'ns' 'line 2 : not a finite'
vtt '0 0\n' 'ns' 'at least 2 points'
for v in '1e-9 1e-9 repeat 1e-8' '1e-9 1e-9 1e-9 repeat 2e-9' 'table no_such.txt'; do
	sed "s/^vftran = .*/vftran = 1e-8 10 $v/" "$WORK/vt_rlc.peec" > "$WORK/vt_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 vt_bad.peec > vt_bad.out 2>&1) && vtbad=1
	grep -q 'vftran' "$WORK/vt_bad.out" || vtbad=1
done
if [ "$vtbad" = 0 ]; then
	printf "%-24s -> OK (no file by default, fast-edge warning, 21 invalid inputs rejected)\n" "vftran default/guard"
else
	printf "%-24s -> NG\n" "vftran default/guard" >&2
	status=1
fi

echo "--- rational model of the plane-wave voltage (vectfit = N V)"
# (bv) vectfit_pi.peec の先頭コメント (22) - (25)
# (22) 微小ループに台形波の電界 : v(t) = -(E0 A/c) x'(t)。跳びの前後 2 ns は比べない
sed -e '/^transient/d' -e 's/^end$/vectfit = 1 V\nvftran = 400e-9 400 50e-9 100e-9\nend/' "$SRC/loop_tran.peec" > "$WORK/vv_loop.peec"
run vv_loop.peec
awk -F, 'function abs(v) { return (v < 0) ? -v : v }
$1 == "V" { t = $4 * 1e9; if ((abs(t) < 2) || (abs(t - 50) < 2) || (abs(t - 150) < 2) || (abs(t - 200) < 2)) next;
	s = (t < 50) ? 2e7 : (((t > 150) && (t < 200)) ? -2e7 : 0); K = 0.04 / 2.99792458e8;
	n++; j = $3; d = abs($5 + (K * s)); if (!(d <= mx)) mx = d }
END { e = mx / (K * 2e7); ok = (n == 390) && (j == "0") && (e <= 0.01);
	printf "%-24s n=%d max|dv|/peak=%.4f -> %s (<= 0.01)\n", "vfit V loop (d/dt)", n, e, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' "$WORK/vftran.csv" || status=1
# (23) 同じループを 1 uH - 1 ohm - 1 nF で閉じた直列共振 (約 4 MHz) のコンデンサの電圧
vvl="$(getL)"; vvr="$(getR)"
sed -e '/^port/d' -e '/^frequency/d' -e 's/^end$/inductor = L1 5 6 1e-6\nresistor = 6 7 1\ncapacitor = 7 1 1e-9\nport = 1 7 50\nfrequency = 5e5 1e7 95\nend/' "$WORK/vv_loop.peec" | sed -e 's/^vectfit.*/vectfit = 3 V/' -e 's/^vftran.*/vftran = 10e-6 5000 50e-9/' > "$WORK/vv_res.peec"
run vv_res.peec
awk -F, -v ll="$vvl" -v rl="$vvr" 'function g(t) { return (t <= 0) ? 0 : (1 - (exp(-al * t) * (cos(w * t) + ((al / w) * sin(w * t))))) }
BEGIN { L = 1e-6 + ll; R = 1 + rl; al = R / (2 * L); w = sqrt((1 / (L * 1e-9)) - (al * al)); K = 0.04 / 2.99792458e8 }
$1 == "V" { v = -(K / 50e-9) * (g($4) - g($4 - 50e-9)); n++; a = (v < 0) ? -v : v; if (a > pk) pk = a; d = $5 - v; if (d < 0) d = -d; if (!(d <= mx)) mx = d }
END { ok = (n == 5001) && (mx <= 0.01 * pk);
	printf "%-24s n=%d f0=%.3f MHz Q=%.1f max|dv|/peak=%.4f -> %s (<= 0.01)\n", "vfit V resonant loop", n, w / 6283185.307, w / (2 * al), mx / pk, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' "$WORK/vftran.csv" || status=1
# (24) ダイポールを波源側へ 1 m / 反対側へ 3 m 動かしても、波面が届いてからの波形は同じ。
#      1 m 動かしたものは pw.csv から組んだ周期 1/df の台形波列の応答とも比べる
for x in 0 -3 1; do
	awk -v x="$x" '/^wire/ { $3 = x; $6 = x } /^node/ { $4 = x } /^farfield/ { next }
		/^frequency/ { print "vectfit = 24 V"; print "vftran = 100e-9 400 4e-9 6e-9"; print "frequency = 5e6 7.5e8 149"; next } { print }' "$SRC/dipole_pw.peec" > "$WORK/vv_dip.peec"
	run vv_dip.peec
	cp "$WORK/vftran.csv" "$WORK/vv_x$x.csv"
done
paste -d, "$WORK/vv_x0.csv" "$WORK/vv_x-3.csv" "$WORK/vv_x1.csv" | awk -F, 'function abs(v) { return (v < 0) ? -v : v }
$1 == "V" { n++; if (abs($5) > pk) pk = abs($5); for (i = 10; i <= 15; i += 5) { d = abs($i - $5); if (!(d <= mx)) mx = d } }
END { ok = (n == 401) && (mx <= 0.001 * pk);
	printf "%-24s n=%d max|dv|/peak=%.2e -> %s (<= 1e-3)\n", "vfit V translation", n, mx / pk, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' || status=1
awk -F, 'function sinc(z) { return (z == 0) ? 1 : (sin(z) / z) }
	FNR == NR { if (FNR > 1) { n++; f[n] = $2 + 0; re[n] = $3 + 0; im[n] = $4 + 0 } next }
	FNR == 1 { pi = atan2(0, -1); df = f[1]; tr = 4e-9; w = 6e-9; tc = tr + (w / 2) + (1 / 2.99792458e8);
		for (k = 1; k <= n; k++) { a = (w + tr) * sinc(pi * f[k] * tr) * sinc(pi * f[k] * (w + tr)); p = -2 * pi * f[k] * tc; xr[k] = a * cos(p); xi[k] = a * sin(p) }
		next }
	$1 == "V" { s = ((2 * re[1]) - re[2]) * (w + tr); m++;
		for (k = 1; k <= n; k++) { p = 2 * pi * f[k] * $4; s += 2 * ((((re[k] * xr[k]) - (im[k] * xi[k])) * cos(p)) - (((re[k] * xi[k]) + (im[k] * xr[k])) * sin(p))) }
		d = (df * s) - $5; if (d < 0) d = -d; if (!(d <= mx)) mx = d; v = ($5 < 0) ? -$5 : $5; if (v > pk) pk = v }
	END { ok = (n == 150) && (m == 401) && (mx <= 0.02 * pk);
		printf "%-24s n=%d rows=%d max|dv|/peak=%.4f -> %s (<= 0.02)\n", "vfit V PEEC dipole", n, m, mx / pk, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' "$WORK/pw.csv" "$WORK/vftran.csv" || status=1
# (25) 平面波が無い、位相が 0 / 180 度でない、Y 専用の機能との併用は拒否
vvbad=0
for v in '/^planewave/d' 's/^planewave = .*/planewave = 90 0 2 1.0 45/' 's/^vectfit.*/vectfit = 1 V\nvfspice = 1/' 's/^vectfit.*/vectfit = 1 V\nvfpassive = 1/'; do
	sed "$v" "$WORK/vv_loop.peec" > "$WORK/vv_bad.peec"
	(cd "$WORK" && "$PEEC" -n 1 vv_bad.peec > vv_bad.out 2>&1) && vvbad=1
	grep -Eq 'vectfit = n' "$WORK/vv_bad.out" || vvbad=1
done
if [ "$vvbad" = 0 ]; then
	printf "%-24s -> OK (4 invalid inputs rejected)\n" "vfit V guard"
else
	printf "%-24s -> NG\n" "vfit V guard" >&2
	status=1
fi

echo "--- input robustness"
# (1) 誤った入力は黙って別の値で解かず、キーの名前の入ったメッセージを出して終了コード 1 で終わる。
#     1 行 1 件 (| は改行)。どれも以前は終了コード 0 で通るか、異常終了した
RB="$WORK/robust"
mkdir -p "$RB"
printf '# Hz S RI R 50ohm\n1 0 0\n1e10 0 0\n' > "$RB/r_opt.s1p"
printf '[Version] 2.0\n# Hz S RI R 50\n[Number of Ports] 2\n[Two-Port Data Order] 12_21 a b\n[Network Data]\n1 0 0 1 0 1 0 0 0\n1e10 0 0 1 0 1 0 0 0\n[End]\n' > "$RB/r_ord.ts"
rbn=0; rbbad=""
while IFS= read -r v; do
	rbn=$((rbn + 1))
	key="${v##*|}"; key="${key%%[ =_]*}"
	{ printf 'OpenPEEC 1 0\nresistor = 1 0 50\nport = 1 0 50\nfrequency = 1e6 1e9 2\nnode = 1 0 0 0\nnode = 2 0.2 0 0\n'
	  printf '%s\n' "$v" | tr '|' '\n'; echo end; } > "$RB/bad.peec"
	rc=0
	(cd "$RB" && "$PEEC" -n 1 bad.peec > bad.out 2>&1) || rc=$?
	if [ "$rc" != 1 ] || ! grep -q "^\*\*\* .*$key" "$RB/bad.out"; then
		rbbad="$rbbad [$v : exit $rc]"
	fi
done <<'EOL'
resistor = 1 0 1k
resistor = 1 0 nan
resistor = 1 0 inf
resistor = 1 0 1e999
capacitor = 1 0 1pF
inductor = L1 1 0 1u
inductor = L1 1 0 1e-6|inductor = L2 1 0 1e-6|mutual = L1 L2 0.5x
excitation = 1 1A
vsource = 1 0 1 9O
node = 3 0 O 0
port = 1 0 0
port = 1 0 -50
port = 1 0 fifty
port = 1 0 50ohm
port = 1 0 inf
frequency = 1MHz 1GHz 2
frequency = 1e6 1e9 1.5
frequency = 1e6 1e9 2 LOG
tline = 1 0 2 0 50 nan
tline = 1 0 2 0 rlgc 1 0 2.5e-7 0 1e-10 nan
tline = 1 0 2 0 coax 1 1e-3 nan 3e-3 5e7
mtl = nan 0 0 1 2|mtl_l = 2.5e-7|mtl_c = 1e-10
mtl = 1 0 0 1 2|mtl_c = 1e-10|mtl_l = nan
mtl = 1 0 0 1 2|mtl_ref = shield 5e-3|mtl_wire = 0 abc2 1e-3
mtl = 1 0 0 1 2|mtl_ref = plane|mtl_bar = 0 1e-3 1e-3x 1e-4
mtl = 1 0 0 1 2|mtl_wire = 0 0 1e-3|mtl_ref = shield 5mm
mtl = 1 0 0 1 2|mtl_wire = 0 0 1e-3|mtl_ref = shield 5e-3 1e-3|mtl_skin = 1|mtl_sigma = inf
wire = 0 0 0 0.2 0 0 1mm 5.8e7 4
wire = 0 0 0 0.2 0 0 1e-3 5.8e7 4.5
wire = 0 0 0 0.2 0 0 1e-3 5.8e7 2147483647
bar = 0 0 0 0.2 0 0 1e-3 1e-3 5.8e7 4 2 2x
plate = 0 0 0 0.2 0 0 0 0.2 O 1e-3 5.8e7 2 2
quad = 0 0 0 1 0 0 1 1 0 0 1 0 1e-3 5.8e7x 2 2
tube = 0 0 0 0 0 1 0.1 0 0 1e-3 5.8e7 8 1 1 1x
helix = 0 0 0 0 0 1 0.02 0 0 0 1 1e-3 5.8e7 2147483647 1 2
skineffect = yes
capacitance = true
capacitance = 2
retardation = yes
acceleration = on
distribution = yes
compression = no
grading = yes
transient = yes
passivity = 1x
touchstone = 2.0a
capacitance =
farfield = 2147483647 24
farfield = 1000000 1000000
nearfield = 0 0 1 1 0 1 2147483647 0 0
nearfield = 0 0 1 1 0 1 1000000 1000000 0
planewave = 9O 0 1 1
groundplane = O
nodetol = 1um
gmin = 0x
sparam = r_opt.s1p 1 0
sparam = r_ord.ts 1 0 2 0
EOL
if [ -z "$rbbad" ]; then
	printf "%-24s -> OK (%d invalid inputs rejected)\n" "input bad values" "$rbn"
else
	printf "%-24s -> NG%s\n" "input bad values" "$rbbad" >&2
	status=1
fi
# (2) = の前後の空白の有無、1e3 = 1000、# の後ろの注釈、100 語を超える title :
#     50 ohm 2 本の並列 = 25 ohm を 1001 点。後の frequency 行は log を引き継がず、中点は算術平均
{ printf 'OpenPEEC 1 0\ntitle ='; awk 'BEGIN { for (i = 0; i < 120; i++) printf " w%d", i; print "" }'
  printf '  # indented = comment\nresistor=1 0 50\nresistor= 1 0 50 # load\nport =1 0 50\nfrequency = 1e6 1e9 2 log\nfrequency = 1e6 1e9 1e3 # points\ngrading = 0 #x\nresistor 1 0 50\nfuture_key = 1\nend\n'; } > "$RB/good.peec"
(cd "$RB" && "$PEEC" -n 1 good.peec > good.out 2>&1) || true
if awk -F, 'NR > 1 { n++; d = $4 - 0; if (d < 0) d = -d; e = $3 - 25; if (e < 0) e = -e; if (!(e + d <= mx)) mx = e + d; if (n == 501) fm = $2 }
	END { d = (fm - 5.005e8) / 5.005e8; if (d < 0) d = -d; exit ((n == 1001) && (mx <= 1e-9) && (d <= 1e-9)) ? 0 : 1 }' "$RB/zin.csv" &&
   grep -q 'warning.*resistor 1 0 50' "$RB/good.out" && grep -q "unknown key 'future_key'" "$RB/peec.log"; then
	printf "%-24s -> OK (25 ohm at 1001 points, warning and note)\n" "input spelling"
else
	printf "%-24s -> NG\n" "input spelling" >&2
	status=1
fi
# (3) 結合係数 : 負のインダクタンスを作る組・同じ対の 2 行・mutual が指す名前の重複は拒否。
#     |k| = 1 (3 巻線とも) は正しい入力で、1 uH : 1 uH の理想結合 + 50 ohm = jwL || 50
rbmut() {
	{ printf 'OpenPEEC 1 0\ninductor = L1 1 0 1e-6\ninductor = L2 2 0 1e-6\ninductor = L3 3 0 1e-6\nresistor = 2 0 50\nresistor = 3 0 1e9\nport = 1 0 50\nfrequency = 1e6 1e6 0\n'
	  printf '%s\n' "$1" | tr '|' '\n'; echo end; } > "$RB/mut.peec"
	(cd "$RB" && "$PEEC" -n 1 mut.peec > mut.out 2>&1)
}
rbbad=0
for v in 'mutual = L1 L2 0.9|mutual = L2 L3 0.9|mutual = L1 L3 -0.9' 'mutual = L1 L2 0.4|mutual = L2 L1 0.4' 'inductor = L1 3 0 1e-6|mutual = L1 L2 0.5'; do
	if rbmut "$v"; then rbbad=1; fi
	grep -q '^\*\*\* mutual' "$RB/mut.out" || rbbad=1
done
rbmut 'inductor = L9 1 0 1e3|inductor = L9 1 0 1e3|mutual = L1 L2 1|mutual = L2 L3 -1|mutual = L1 L3 -1' || rbbad=1
awk -F, -v bad="$rbbad" 'NR == 2 { x = 2 * 3.141592653589793; d = (x * x) + 2500; r = 50 * x * x / d; y = 2500 * x / d;
		a = ($3 - r) / r; b = ($4 - y) / y; if (a < 0) a = -a; if (b < 0) b = -b; n = 1 }
	END { ok = n && (bad == 0) && (a <= 1e-5) && (b <= 1e-5);
		printf "%-24s |k|=1 dR=%.1e dX=%.1e, 3 invalid sets -> %s (<= 1e-5)\n", "input mutual", a, b, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' "$RB/zin.csv" || status=1
# (4) 区間が nodetol より短いと両端が併合されて R も L も消える : 拒否する。
#     nodetol を小さくすれば直流抵抗 l / (sigma pi a^2) = 21.952406 ohm
printf 'OpenPEEC 1 0\nnode = 1 0 0 0\nnode = 2 4e-7 0 0\nwire = 0 0 0 4e-7 0 0 1e-8 5.8e7 100\nport = 1 2 50\nfrequency = 1e9 1e9 0\nend\n' > "$RB/short.peec"
rbbad=0
(cd "$RB" && "$PEEC" -n 1 short.peec > short.out 2>&1) && rbbad=1
grep -q 'nodetol' "$RB/short.out" || rbbad=1
sed 's/^port/nodetol = 1e-12\nport/' "$RB/short.peec" > "$RB/short2.peec"
(cd "$RB" && "$PEEC" -n 1 short2.peec > /dev/null 2>&1) || rbbad=1
awk -F, -v bad="$rbbad" 'NR == 2 { e = 4e-7 / (5.8e7 * 3.141592653589793 * 1e-16); d = ($3 - e) / e; if (d < 0) d = -d; n = 1 }
	END { ok = n && (bad == 0) && (d <= 1e-6); printf "%-24s dR=%.1e -> %s (short cells rejected, <= 1e-6)\n", "input nodetol", d, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' "$RB/zin.csv" || status=1
#     両端を接地した 1 区間の導体は短いのではない (正しい入力) : 2 区間に分けたものと同じ
for n in 1 2; do
	printf 'OpenPEEC 1 0\nnode = 1 0 0 0\nnode = 0 0.1 0 0\nnode = 0 0 0.005 0\nnode = 0 0.1 0.005 0\nwire = 0 0 0 0.1 0 0 1e-3 5.8e7 %d\nwire = 0 0.005 0 0.1 0.005 0 1e-3 5.8e7 %d\nport = 1 0 50\nfrequency = 1e8 1e8 0\nend\n' $n $n > "$RB/gnd.peec"
	rm -f "$RB/zin.csv"
	(cd "$RB" && "$PEEC" -n 1 gnd.peec > /dev/null 2>&1) || true
	mv "$RB/zin.csv" "$RB/gnd$n.csv" 2> /dev/null || : > "$RB/gnd$n.csv"
done
cat "$RB/gnd1.csv" "$RB/gnd2.csv" | awk -F, '$1 == 1 { x[++n] = $4 }
	END { d = 1; if (n == 2) { d = (x[1] - x[2]) / x[2]; if (d < 0) d = -d } ok = (n == 2) && (d <= 1e-6); printf "%-24s dX=%.1e -> %s (<= 1e-6)\n", "input grounded guard", d, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' || status=1
# (5) 対角の S = diag(1.0001, 0.9997) の最大特異値は 1.0001 (上位 2 つが近く、べき乗法では収束しない)
printf '# MHz S RI R 50\n1 1.0001 0 0 0 0 0 0.9997 0\n2 1.0001 0 0 0 0 0 0.9997 0\n' > "$RB/r_act.s2p"
printf 'OpenPEEC 1 0\nsparam = r_act.s2p 1 0 2 0\nport = 1 0 50\nport = 2 0 50\nfrequency = 1e6 2e6 1\npassivity = 1\nend\n' > "$RB/act.peec"
(cd "$RB" && "$PEEC" -n 1 act.peec > act.out 2>&1) || true
rbbad=0
grep -q 'NOT passive' "$RB/peec.log" || rbbad=1
awk -F, -v bad="$rbbad" 'NR > 1 { n++; d = $2 - 1.0001; if (d < 0) d = -d; if (!(d <= mx)) mx = d }
	END { ok = (n == 2) && (bad == 0) && (mx <= 1e-10); printf "%-24s max|dsigma|=%.1e -> %s (<= 1e-10)\n", "passivity close sigma", mx, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' "$RB/passivity.csv" || status=1
# (6) 解が有限でない (jwC がオーバーフロー) ときは nan を書いて正常終了しない。
#     長いファイル名でバッファをあふれさせない (open error で終了コード 1)
printf 'OpenPEEC 1 0\ncapacitor = 1 0 1e308\nport = 1 0 50\nfrequency = 1e9 1e9 0\nend\n' > "$RB/inf.peec"
rc=0; (cd "$RB" && "$PEEC" -n 1 inf.peec > inf.out 2>&1) || rc=$?
rc2=0; (cd "$RB" && "$PEEC" -n 1 "$(awk 'BEGIN { for (i = 0; i < 9000; i++) printf "a" }')" > long.out 2>&1) || rc2=$?
if [ "$rc" = 1 ] && grep -q 'not finite' "$RB/inf.out" && [ "$rc2" = 1 ] && grep -q 'open error' "$RB/long.out"; then
	printf "%-24s -> OK (overflow and long file name stop with a message)\n" "input exit code"
else
	printf "%-24s -> NG (exit %s %s)\n" "input exit code" "$rc" "$rc2" >&2
	status=1
fi
# (7) 導体形状が無いときの farfield / nearfield / distribution : ログの出力ファイル名はすべて実在する
mkdir -p "$RB/list"
printf 'OpenPEEC 1 0\nresistor = 1 0 50\nport = 1 0 50\nfarfield = 4 4\nnearfield = 0 0 1 0 0 1 0 0 0\ndistribution = 1\nplanewave = 90 0 1 1\nfrequency = 1e6 1e9 2\nend\n' > "$RB/list/list.peec"
(cd "$RB/list" && rm -f ./*.csv && "$PEEC" -n 1 list.peec > /dev/null 2>&1) || true
rbbad=""; rbn=0
for v in $(sed -n 's/^output filename : //p' "$RB/list/peec.log" | tr -d ',\r'); do
	rbn=$((rbn + 1))
	[ -f "$RB/list/$v" ] || rbbad="$rbbad $v"
done
if [ -z "$rbbad" ] && [ "$rbn" -ge 4 ]; then
	printf "%-24s -> OK (%d files)\n" "output list = files" "$rbn"
else
	printf "%-24s -> NG (missing%s)\n" "output list = files" "$rbbad" >&2
	status=1
fi

echo "--- linear magnetic bodies (mball / mrod / mprism)"
# 期待値はすべて閉形式か級数 (mball.peec の先頭コメント (1) - (11))
cp "$SRC/mball.peec" "$WORK/"
MR="$WORK/mb.peec"
# mbz <タグ> <番号...> : $MR を解き、「タグ Re Im ...」(Z11 か、番号 11 12 22 ... の Z) を 1 行で出す
mbz() {
	run mb.peec
	printf '%s' "$1"
	shift
	if [ $# = 0 ]; then awk -F, 'NR == 2 {print " " $3, $4}' "$csv"; return; fi
	for mbk in "$@"; do awk -v k="Z$mbk" '$0 == k {f = 1; next} f && (++n == 2) {printf " %s %s", $2, $3; exit}' "$log"; done
	echo
}
# mbchk <ラベル> <許容> <行数> : 標準入力の「相対誤差 値 期待値」の行を全部判定する (パイプの中は別のシェルなので、status は呼ぶ側で立てる)
mbchk() {
	awk -v lb="$1" -v tol="$2" -v n0="$3" '{n++; e = $1 + 0; if (e < 0) e = -e; if (!(e <= mx)) mx = e; l = $0; sub(/^[^ ]* */, "", l)}
		END {ok = (n == n0) && (mx <= tol + 0); printf "%-24s n=%d max err=%.3e (%s) -> %s (<= %g)\n", lb, n, mx, l, ok ? "OK" : "NG", tol; exit ok ? 0 : 1}'
}
# (1) 同軸ループ 2 本と球 : μr = 10 と、損失のある μr = 1000 (1 - 0.3j)
{
	for n in 0 5; do
		for m in '10' '1000 0.3'; do
			if [ $n = 0 ]; then b=''; else b="mball = 0 0 0 1 $n $m"; fi
			sed "s/^mball = .*/$b/" "$SRC/mball.peec" > "$MR"
			mbz "$n ${m%% *}" 11 12 22
		done
	done
} > "$WORK/mb_1.txt"
mbser() {
	awk -v m="$1" '
	$2 == m {for (i = 1; i <= 6; i++) z[$1,i] = $(i + 2)}
	function pn1(c, n,   k, p0, p1, t, d0, d1) {	# P_n^1 = sinθ dP_n/dc
		p0 = 1; p1 = c; d0 = 0; d1 = 1;
		for (k = 2; k <= n; k++) {t = (((2 * k - 1) * c * p1) - ((k - 1) * p0)) / k; p0 = p1; p1 = t; t = d0 + ((2 * k - 1) * p0); d0 = d1; d1 = t}
		return sqrt(1 - (c * c)) * d1
	}
	END {
		PI = 4 * atan2(1, 1); mu0 = 4e-7 * PI; w = 2 * PI * 1e3; td = (m == 1000) ? 0.3 : 0;
		r[1] = 1.3; h[1] = 0.4; r[2] = 1.2; h[2] = -0.7;
		for (q = 1; q <= 3; q++) {
			i = (q == 3) ? 2 : 1; j = (q == 1) ? 1 : 2;
			ri = sqrt((r[i] ^ 2) + (h[i] ^ 2)); rj = sqrt((r[j] ^ 2) + (h[j] ^ 2)); sr = si = 0;
			for (n = 1; n <= 50; n++) {
				g = PI * mu0 * (r[i] / ri) * (r[j] / rj) * pn1(h[i] / ri, n) * pn1(h[j] / rj, n) / (n * ((ri * rj) ^ n));
				# χ/(n μr + n + 1)、χ = m - 1 - j m tanδ
				a = m - 1; b = -m * td; c = (n * m) + n + 1; d = -n * m * td; e = (c * c) + (d * d);
				sr += g * ((a * c) + (b * d)) / e; si += g * ((b * c) - (a * d)) / e
			}
			k = (2 * q) - 1;
			xr = z[5,k] - z[0,k]; xi = z[5,k+1] - z[0,k+1];
			# Z = jω (L\047 - j L\047\047)
			lr = xi / w; li = -xr / w;
			printf "%.4e %.4e %.4e\n", sqrt(((lr - sr) ^ 2) + ((li - si) ^ 2)) / sqrt((sr * sr) + (si * si)), lr, sr;
			if (td > 0) printf "%.4e %.4e %.4e\n", (li - si) / si, li, si
		}
	}' "$WORK/mb_1.txt"
}
mbser 10 | mbchk "mball loops (series)" 5e-3 3 || status=1
mbser 1000 | mbchk "mball loss (series)" 5e-3 6 || status=1
# (2) 球 2 個 (損失は #1 だけ : 物体ごとの χ を取り違えると L'' が狂う)。
# 2 回目は #1 を Debye 極 μr = 1 + 10/(1 + j f/3 kHz) にする : 1 kHz でちょうど 10 (1 - 0.3j) なので同じ級数 (材料が 2 種類の経路)
for m in '10 0.3' '11 0 1 3e3'; do
{
	for n in 0 5; do
		if [ $n = 0 ]; then b=''; else b="mball = 0 0 0 1 $n $m\nmball = 0 0 2.6 0.8 $n 50"; fi
		sed -e "s/^mball = .*/$b/" -e 's/ 0 0 -0.7 / 0 0 1.9 /; s/ 1.2017157 0 -0.7 / 1.1015727 0 1.9 /' "$SRC/mball.peec" > "$MR"
		mbz "$n" 11 12 22
	done
} > "$WORK/mb_2.txt"
awk '
	{for (i = 1; i <= 6; i++) z[$1,i] = $(i + 1)}
	function pn1(c, n,   k, p0, p1, t, d0, d1) {
		p0 = 1; p1 = c; d0 = 0; d1 = 1;
		for (k = 2; k <= n; k++) {t = (((2 * k - 1) * c * p1) - ((k - 1) * p0)) / k; p0 = p1; p1 = t; t = d0 + ((2 * k - 1) * p0); d0 = d1; d1 = t}
		return sqrt(1 - (c * c)) * d1
	}
	END {
		PI = 4 * atan2(1, 1); mu0 = 4e-7 * PI; w = 2 * PI * 1e3; N = 24; D = 2.6;
		zb[1] = 0; zb[2] = D; ab[1] = 1; ab[2] = 0.8; mb[1] = 10; mb[2] = 50; tb[1] = 0.3; tb[2] = 0;
		r[1] = 1.3; h[1] = 0.4; r[2] = 1.1; h[2] = 1.9;
		for (n = 0; n <= 2 * N; n++) {bc[n,0] = 1; for (k = 1; k <= n; k++) bc[n,k] = bc[n-1,k-1] + ((k < n) ? bc[n-1,k] : 0)}
		for (j = 1; j <= 2; j++) for (b = 1; b <= 2; b++) for (n = 1; n <= N; n++) {
			u = h[j] - zb[b]; R = sqrt((r[j] ^ 2) + (u ^ 2)); s = r[j] / R; A[j,b,n] = s * pn1(u / R, n) / (2 * n * (R ^ n)); B[j,b,n] = C[j,b,n] = 0
		}
		for (j = 1; j <= 2; j++) for (it = 0; it < 60; it++) {
			for (b = 1; b <= 2; b++) for (n = 1; n <= N; n++) {
				t = A[j,b,n]; v = 0;
				# 相手の球 o の r^-(k+1) P_k を中心 b で展開 : 2 が +z 側なら (-1)^k C(n+k,k)/D^(n+k+1)、1 から見た 2 は (-1)^n
				for (k = 1; k <= N; k++) {
					e = bc[n+k,k] / (D ^ (n + k + 1)) * ((((b == 1) ? k : n) % 2) ? -1 : 1);
					t += B[j,3-b,k] * e; v += C[j,3-b,k] * e
				}
				# χ/(n μr + n + 1) = (a + jb)/(c + jd)
				a1 = mb[b] - 1; b1 = -mb[b] * tb[b]; c1 = (n * mb[b]) + n + 1; d1 = n * b1; e = (c1 * c1) + (d1 * d1);
				fr = -n * (ab[b] ^ (2 * n + 1)) * ((a1 * c1) + (b1 * d1)) / e; fi = -n * (ab[b] ^ (2 * n + 1)) * ((b1 * c1) - (a1 * d1)) / e;
				Bn[b,n] = (t * fr) - (v * fi); Cn[b,n] = (t * fi) + (v * fr)
			}
			for (b = 1; b <= 2; b++) for (n = 1; n <= N; n++) {B[j,b,n] = Bn[b,n]; C[j,b,n] = Cn[b,n]}
		}
		for (q = 1; q <= 3; q++) {
			i = (q == 3) ? 2 : 1; j = (q == 1) ? 1 : 2; L = M = 0;
			for (b = 1; b <= 2; b++) for (n = 1; n <= N; n++) {L -= 4 * PI * mu0 * A[i,b,n] * B[j,b,n]; M -= 4 * PI * mu0 * A[i,b,n] * C[j,b,n]}
			x = (z[5,2*q] - z[0,2*q]) / w; y = -(z[5,2*q-1] - z[0,2*q-1]) / w;
			printf "%.4e %.4e %.4e\n%.4e %.4e %.4e\n", (x - L) / L, x, L, (y - M) / M, y, M
		}
	}' "$WORK/mb_2.txt" | mbchk "$([ "${m#11}" = "$m" ] && echo 'mball two bodies' || echo 'mball two, one dispersive')" 5e-3 6 || status=1
done
# (3) 中実の円柱 (半径 1、長さ 20、μr = 4) と、中央を囲む半径 2.2 のループ
{
	for n in 0 2; do
		if [ $n = 0 ]; then b=''; else b="mrod = 0 0 -10.4 0 0 9.6 1 0 20 16 2 4"; fi
		sed -e "s/^mball = .*/$b/" -e '/^helix = 0 0 -0.7/d; /^resistor = 4/d; /^port = 3/d' -e 's/^helix = 0 0 0.4/helix = 0 0 -0.4/; s/ 1.3018587 0 0.4 / 2.2031454 0 -0.4 /' "$SRC/mball.peec" > "$MR"
		mbz $n
	done
} | awk '
	{x[$1] = $3}
	function bi(n, x,   k, t, s) {t = (n == 0) ? 1 : (x / 2); s = t; for (k = 1; k < 60; k++) {t *= (x * x / 4) / (k * (k + n)); s += t} return s}
	function bk(n, x,   i, s, t, c) {s = 0; for (i = 0; i <= 120; i++) {t = i * 0.08; c = (exp(t) + exp(-t)) / 2; if (x * c > 600) break; s += ((i == 0) ? 0.04 : 0.08) * exp(-x * c) * ((n == 0) ? 1 : c)} return s}
	END {
		PI = 4 * atan2(1, 1); b = 2.2; m = 4; nk = 80; h = 6 / nk; s = 0;
		# 端 (k = 0) の被積分関数は (μr - 1)/(2 b^2)。Simpson
		for (i = 0; i <= nk; i++) {
			k = i * h; if (i == 0) f = (m - 1) / (2 * b * b);
			else {i0 = bi(0, k); i1 = bi(1, k); f = (bk(1, k * b) ^ 2) * (m - 1) * i0 * i1 / ((m * bk(0, k) * i1) + (bk(1, k) * i0))}
			s += f * h / 3 * (((i == 0) || (i == nk)) ? 1 : (i % 2) ? 4 : 2)
		}
		L = 2 * 4e-7 * PI * b * b * s; y = (x[2] - x[0]) / (2 * PI * 1e3); printf "%.4e %.5e %.5e\n", (y - L) / L, y, L
	}' | mbchk "mrod solid (Bessel)" 1e-2 1 || status=1
# mbrect <x> <先の x> <高さの半分> <節点> [偏角] : 軸に平行な辺を x に持つ矩形の 1 巻き (隙間は帰りの辺の端に 1e-4)
mbrect() {
	awk -v x="$1" -v y="$2" -v h="$3" -v n="$4" -v a="${5:-0}" 'function p(r, z) {return sprintf("%.12g %.12g %.12g", r * cos(a), r * sin(a), z)}
		BEGIN {
			w = " 1e-4 5.8e7 1\n"; e = y + ((x - y) * 0.9999);
			printf "node = %d %s\nnode = %d %s\n", n, p(x, -h), n + 1, p(e, -h);
			printf "wire = %s %s%s", p(x, -h), p(x, h), w; printf "wire = %s %s%s", p(x, h), p(y, h), w;
			printf "wire = %s %s%s", p(y, h), p(y, -h), w; printf "wire = %s %s%s", p(y, -h), p(e, -h), w
		}'
}
mbcore='mrod = 0 0 -0.005 0 0 0.005 0.02 0.01 2 24 2'
# (2b) 透磁率の分散 : 同軸ループと球。Debye 極 + Lorentz 極で、μ' が負になる共振の上まで 5 点。
#      ΔL_ij(f) = Σ_n (n + 1) χ(f)/(n μr(f) + n + 1) G_n (mbser と同じ級数)
for n in 0 5; do
	if [ $n = 0 ]; then b=''; else b="mball = 0 0 0 1 $n 121 0 1 3e3 80 lorentz 2e4 40 1.5e4"; fi
	sed -e "s/^mball = .*/$b/; s/^frequency = .*/frequency = 1e2 1e6 4 log/" "$SRC/mball.peec" > "$MR"
	run mb.peec
	cp "$csv" "$WORK/mb_d$n.csv"
done
paste -d, "$WORK/mb_d0.csv" "$WORK/mb_d5.csv" | tr -d '\r' | awk -F, '
	function pn1(c, n,   k, p0, p1, t, d0, d1) {
		p0 = 1; p1 = c; d0 = 0; d1 = 1;
		for (k = 2; k <= n; k++) {t = (((2 * k - 1) * c * p1) - ((k - 1) * p0)) / k; p0 = p1; p1 = t; t = d0 + ((2 * k - 1) * p0); d0 = d1; d1 = t}
		return sqrt(1 - (c * c)) * d1
	}
	NR > 1 && $1 == 1 {
		PI = 4 * atan2(1, 1); w = 2 * PI * $2; f = $2;
		x = f / 3e3; e = 1 + (x * x); mr = 1 + (80 / e); mi = -80 * x / e;
		a = 1 - ((f / 2e4) ^ 2); b = f * 1.5e4 / (2e4 * 2e4); e = (a * a) + (b * b); mr += 40 * a / e; mi -= 40 * b / e;
		R = sqrt((1.3 ^ 2) + (0.4 ^ 2)); sr = si = 0;
		for (n = 1; n <= 50; n++) {
			g = PI * 4e-7 * PI * ((1.3 / R) ^ 2) * (pn1(0.4 / R, n) ^ 2) / (n * (R ^ (2 * n)));
			c = (n * mr) + n + 1; d = n * mi; e = (c * c) + (d * d);
			sr += g * (((mr - 1) * c) + (mi * d)) / e; si += g * ((mi * c) - ((mr - 1) * d)) / e
		}
		lr = ($11 - $4) / w; li = -($10 - $3) / w; if (mr < 0) neg = 1;
		printf "%.4e mu=%.4g%+.4gj\n", sqrt(((lr - sr) ^ 2) + ((li - si) ^ 2)) / sqrt((sr * sr) + (si * si)), mr, mi
	}
	END {if (!neg) print "1 no negative permeability in the sweep"}' | mbchk "mball dispersion (series)" 5e-3 5 || status=1
# (2c) 材料の違う環状の芯 2 個 (ferrite.peec) : ΔL(f) = Σ μ0 (μr(f) - 1) h ln(ro/ri)/2π
cp "$SRC/ferrite.peec" "$WORK/"
run ferrite.peec
cp "$csv" "$WORK/mb_f.csv"
sed '/^mrod/d' "$SRC/ferrite.peec" > "$MR"
run mb.peec
paste -d, "$csv" "$WORK/mb_f.csv" | tr -d '\r' | awk -F, '
	function add(f0, de, g,   a, b, e) {a = (g > 0) ? (1 - ((f / f0) ^ 2)) : 1; b = (g > 0) ? (f * g / (f0 * f0)) : (f / f0); e = (a * a) + (b * b); mr += de * a / e; mi -= de * b / e}
	NR > 1 {
		f = $2; w = 8 * atan2(1, 1) * f; if (f > 1e4) hi = 1;
		mr = 1; mi = 0; add(2.5e6, 1500, 2e6); add(8e5, 799, 0); k = 2e-7 * 0.01 * log(2); sr = k * (mr - 1); si = k * mi; if (mr < 0) neg = 1;
		mr = 5; mi = 0; add(2e7, 90, 0); add(3e8, 30, 0); k = 2e-7 * 0.006 * log(15 / 8); sr += k * (mr - 1); si += k * mi;
		lr = ($11 - $4) / w; li = -($10 - $3) / w; d = sqrt(((lr - sr) ^ 2) + ((li - si) ^ 2)) / sqrt((sr * sr) + (si * si)); printf "%.4e f=%g L=%.5e%+.5ej\n", d, f, lr, li
	}
	END {if (!neg || !hi) print "1 the sweep misses the resonance"}' | mbchk "ferrite cores (exact)" 1e-4 21 || status=1
# (2e) 透磁率の表 (ferrite_table.peec) : 表の点と、対数の中点 (2 行の平均)。もう 1 個、表と同じ芯 (材料が 1 種類) と、
#      極で書いた芯 (2 種類) を足しても、それぞれの閉形式の和
cp "$SRC/ferrite_table.peec" "$SRC/ferrite_table.txt" "$WORK/"
for b in '' 'mrod = 0 0 0.002 0 0 0.008 0.015 0.008 2 24 2 table ferrite_table.txt kHz' 'mrod = 0 0 0.002 0 0 0.008 0.015 0.008 2 24 2 125 0 5 2e7 90 3e8 30'; do
	sed "s/^port/$b\nport/" "$SRC/ferrite_table.peec" > "$MR"
	run mb.peec
	cp "$csv" "$WORK/mb_t.csv"
	sed '/^mrod/d' "$SRC/ferrite_table.peec" > "$MR"
	run mb.peec
	paste -d, "$csv" "$WORK/mb_t.csv" | tr -d '\r' | awk -F, -v b="$b" '
		NR > 1 {
			split("2300 2350 1900 -20 0.8", re, " "); split("5 60 900 300 12", im, " ");
			f = $2; w = 8 * atan2(1, 1) * f; i = int(NR / 2); j = i + (NR % 2);
			mr = (re[i] + re[j]) / 2; mi = -(im[i] + im[j]) / 2; k = 2e-7 * 0.01 * log(2); sr = k * (mr - 1); si = k * mi;
			k = 2e-7 * 0.006 * log(15 / 8);
			if (b ~ /table/) {sr += k * (mr - 1); si += k * mi}
			else if (b != "") {x = f / 2e7; y = f / 3e8; sr += k * (4 + (90 / (1 + (x * x))) + (30 / (1 + (y * y)))); si -= k * ((90 * x / (1 + (x * x))) + (30 * y / (1 + (y * y))))}
			lr = ($11 - $4) / w; li = -($10 - $3) / w; printf "%.4e f=%g L=%.5e%+.5ej\n", sqrt(((lr - sr) ^ 2) + ((li - si) ^ 2)) / sqrt((sr * sr) + (si * si)), f, lr, li
		}'
done | mbchk "ferrite table (exact)" 1e-4 27 || status=1
: > "$WORK/mb_path.txt"
# (2d) 2 つの解き方 (材料が 1 種類 = 三重対角、2 種類 = 周波数ごとの LU) : 遠くに小さい別の材料の球を置いても同じ。
#      損失の小さい共振の近く (μ' = -1 〜 -30) では三重対角の消去に行の交換が要る
for m in '' '\nmball = 0 0 400 1e-3 1 1.5'; do
	for b in 'mball = 0 0 0 1 2' 'mrod = 0.1 0 -0.5 0 0 0.5 0.9 0.3 3 12 2'; do
		sed -e "s/^mball = .*/$b 31 0 1 lorentz 1e4 30 300$m/; s/^frequency = .*/frequency = 1.1e4 5e4 39/" "$SRC/mball.peec" > "$MR"
		run mb.peec
		grep -c 'several materials' "$log" >> "$WORK/mb_path.txt" || true
		tr -d '\r' < "$csv" | sed 1d
	done
done | awk -F, '{r[NR] = $3; x[NR] = $4} END {n = NR / 2; for (i = 1; i <= n; i++) {d = sqrt(((r[i] - r[i+n]) ^ 2) + ((x[i] - x[i+n]) ^ 2)) / sqrt((r[i] ^ 2) + (x[i] ^ 2)); if (!(d <= mx)) mx = d}
	printf "%.4e %d points\n", (NR == 320) ? mx : 1, n}' > "$WORK/mb_2d.txt"
[ "$(tr '\n' ' ' < "$WORK/mb_path.txt")" = '0 0 1 1 ' ] || echo '1 wrong solver' > "$WORK/mb_2d.txt"
mbchk "mrod two solvers" 1e-7 1 < "$WORK/mb_2d.txt" || status=1
# (4) 軸上の線 (1000 (1 - 0.2j)、100 Hz と 10.05 kHz と 20 kHz)。オプションと同時に
for o in '' 'skineffect = 1\nacceleration = 1\n' 'capacitance = 1\n'; do
	for b in '' "$mbcore 1000 0.2"; do
		{ printf "OpenPEEC 1 0\ntitle = toroid core\n$o"; mbrect 0 2 2 1; printf '%s\nport = 1 2 50\nfrequency = 100 20000 2\nend\n' "$b"; } > "$MR"
		run mb.peec
		cp "$csv" "$WORK/mb_4$([ -z "$b" ] && echo 0).csv"
	done
	paste -d, "$WORK/mb_40.csv" "$WORK/mb_4.csv" | awk -F, 'NR > 1 {
		w = 2 * 4 * atan2(1, 1) * $2; g = 2e-7 * 0.01 * log(2); r = ($10 - $3) / w; x = ($11 - $4) / w;
		printf "%.4e L\047=%.6e\n%.4e L\047\047=%.6e\n", (x / (g * 999)) - 1, x, (r / (g * 200)) - 1, r}'
done | mbchk "mrod toroid (exact)" 1e-4 18 || status=1
# (5) 6 回と 4 回の巻線
{
	printf 'OpenPEEC 1 0\ntitle = two windings\n%s 1e5\n' "$mbcore"
	i=0
	while [ $i -lt 10 ]; do
		mbrect 0.007 0.023 0.008 $((2 * i + 1)) "$(awk -v i=$i 'BEGIN {print i * 0.8 * atan2(1, 1)}')"
		[ $i = 0 ] || [ $i = 6 ] || echo "resistor = $((2 * i)) $((2 * i + 1)) 1e-3"
		i=$((i + 1))
	done
	printf 'resistor = 12 20 1\nresistor = 12 0 1\nport = 1 12 50\nport = 13 20 50\nfrequency = 1e5 1e5 0\nend\n'
} > "$MR"
mbz x 11 12 22 | awk '{w = 2e5 * 4 * atan2(1, 1); g = w * 2e-7 * 0.01 * log(2) * 99999; printf "%.4e N^2=%.4f\n%.4e N1N2=%.4f\n%.4e N^2=%.4f\n", ($3 / g / 36) - 1, $3 / g, ($5 / g / 24) - 1, $5 / g, ($7 / g / 16) - 1, $7 / g}' | mbchk "mrod N turns, 2 windings" 1e-3 3 || status=1
# (6) 鎖のようにつながった芯 (軸 z と軸 y)。線 1 は芯 1 だけ、線 2 は芯 2 だけを通る (μr は 2e4 と 1e4)
for m in '1 1' '2e4 1e4'; do
	{
	printf "OpenPEEC 1 0\ntitle = linked cores\nmrod = 0 0 -0.003 0 0 0.003 0.02 0.013 2 24 2 ${m% *}\nmrod = 0.0165 -0.003 0 0.0165 0.003 0 0.016 0.0095 2 24 2 ${m#* }\n"
	mbrect -0.0055 -2 2 1
	printf 'node = 3 0.0165 -2 0.006\nnode = 4 0.0165 -2 0.0061\nwire = 0.0165 -2 0.006 0.0165 2 0.006 1e-5 5.8e7 1\nwire = 0.0165 2 0.006 0.0165 2 2 1e-5 5.8e7 1\nwire = 0.0165 2 2 0.0165 -2 2 1e-5 5.8e7 1\nwire = 0.0165 -2 2 0.0165 -2 0.0061 1e-5 5.8e7 1\n'
	printf 'resistor = 2 0 1\nresistor = 4 0 1\nport = 1 2 50\nport = 3 4 50\nfrequency = 1e3 1e3 0\nend\n'
	} > "$MR"
	mbz x 11 12 22
done | awk 'NR == 1 {u = $3; v = $5; t = $7; next} {$3 -= u; $5 -= v; $7 -= t; w = 2e3 * 4 * atan2(1, 1); a = w * 2e-7 * 0.006 * 19999 * log(20 / 13); b = w * 2e-7 * 0.006 * 9999 * log(16 / 9.5); printf "%.4e\n%.4e\n%.4e L=%.5f/%.5f\n", ($3 / a) - 1, $5 / b, ($7 / b) - 1, $3 / a, $7 / b}' | mbchk "mrod linked cores" 3e-3 3 || status=1
# (7) 端の開いた線 (長さ 0.03) と、断面を分けた角線の 1 巻き (μr = 1e5)
for b in '' "$mbcore 1e4"; do
	printf 'OpenPEEC 1 0\ntitle = open wire\nnode = 1 0 0 -0.015\nnode = 2 0 0 0.015\nwire = 0 0 -0.015 0 0 0.015 1e-4 5.8e7 1\n%s\nport = 1 2 50\nfrequency = 1e3 1e3 0\nend\n' "$b" > "$MR"
	mbz x
done | awk '{x[NR] = $3} END {
	PI = 4 * atan2(1, 1); l = 0.015; N = 40; s = 0;
	for (i = 0; i < N; i++) for (k = 0; k < N; k++) {r = 0.01 * exp(log(2) * (i + 0.5) / N); z = 0.01 * ((k + 0.5) / N - 0.5); s += (((z + l) / sqrt((r * r) + ((z + l) ^ 2))) - ((z - l) / sqrt((r * r) + ((z - l) ^ 2)))) / (4 * PI * N * N)}
	e = 9999 * 4e-7 * PI * 2 * PI * 0.01 * log(2) * s * s; y = (x[2] - x[1]) / (2e3 * PI); printf "%.4e %.5e %.5e\n", (y / e) - 1, y, e}' | mbchk "mrod open wire" 1e-3 1 || status=1
# (8) 導体の種類 : 球のそばの長さ 1、幅 0.04 の導体 = 同じ位置の細線
for b in '' 'mball = 0 0 0 1 4 20'; do
	for c in 'wire = 1.5 -0.5 0.3 1.5 0.5 0.3 1e-3 5.8e7 2' 'bar = 1.5 -0.5 0.3 1.5 0.5 0.3 0.04 0.02 5.8e7 2 2 2' 'plate = 1.48 -0.5 0.3 0.04 0 0 0 1 0 1e-3 5.8e7 2 4' \
	         'quad = 1.48 -0.5 0.3 1.52 -0.5 0.3 1.52 0.5 0.3 1.48 0.5 0.3 1e-3 5.8e7 2 4' 'wire = 1.5 -0.5 0.3 1.5 0.5 0.3 0.02 5.8e7 2 3'; do
		printf 'OpenPEEC 1 0\ntitle = strip\nnode = 1 1.5 -0.5 0.3\nnode = 2 1.5 0.5 0.3\n%s\n%s\nport = 1 2 50\nfrequency = 1e6 1e6 0\nend\n' "$c" "$b" > "$MR"
		mbz x
	done
done | awk '{x[NR] = $3} END {for (i = 7; i <= 10; i++) printf "%.4e %.5e %.5e\n", ((x[i] - x[i-5]) / (x[6] - x[1])) - 1, x[i] - x[i-5], x[6] - x[1]}' | mbchk "mball bar/plate/quad" 2e-3 4 || status=1
# 1 巻きを角線の断面分割で作っても、まつわり数は厳密に 1 (節点を経由する循環)
for c in 'wire 1e-4 5.8e7 1' 'bar 2e-3 2e-3 5.8e7 1 2 2'; do
	for b in '' "$mbcore 1e5"; do
		{ printf 'OpenPEEC 1 0\ntitle = turn\n'; mbrect 0.005 0.03 0.012 1 | sed "s/^wire\(.*\) 1e-4 5.8e7 1\$/${c%% *}\1 ${c#* }/"; printf '%s\nport = 1 2 50\nfrequency = 1e5 1e5 0\nend\n' "$b"; } > "$MR"
		mbz x
	done
done | awk '{x[NR] = $3} END {g = 2e5 * 4 * atan2(1, 1) * 2e-7 * 0.01 * log(2) * 99999; printf "%.4e\n%.4e %.6f %.6f\n", ((x[2] - x[1]) / g) - 1, ((x[4] - x[3]) / g) - 1, (x[2] - x[1]) / g, (x[4] - x[3]) / g}' | mbchk "mrod subdivided turn" 5e-4 2 || status=1
# (9) 粗い分割の細長い棒 (長さ 30、軸の分割 4 と 6) のまわりの 6 本のループ : 棒の分の ΔR と ΔX がどちらも半正定値 (受動)
for n in 0 4 6; do
	{
	printf 'OpenPEEC 1 0\ntitle = passive\n'
	i=1
	for c in '3.3 10.1 -0.91 0.41' '2.9 13.4 -0.64 0.77' '3.8 1.7 0.38 0.92' '3.3 10.5 0.56 0.83' '3.2 3.9 0.16 0.99' '3.3 7.9 -0.6 0.8'; do
		echo "$c $i" | awk '{printf "helix = %s 0 %s  %s 0 %s  %s 0.9 %s  0 0.999  1e-2 5.8e12 8  %d %d\nresistor = %d 0 1e-3\nport = %d %d 50\n", $1, $2, $3, $4, $1, $2, $5, $5 + 1, $5 + 1, $5, $5 + 1}'
		i=$((i + 2))
	done
	[ $n = 0 ] || echo "mrod = 0 0 -15 0 0 15 1 0 $n 12 2 1e4 0.01"
	printf 'frequency = 1e6 1e6 0\nend\n'
	} > "$MR"
	mbz $n 11 12 13 14 15 16 21 22 23 24 25 26 31 32 33 34 35 36 41 42 43 44 45 46 51 52 53 54 55 56 61 62 63 64 65 66
	[ $n != 4 ] || grep -c 'much longer' "$log" > "$WORK/mb_long.txt" || true
done > "$WORK/mb_9.txt"
awk '
	{for (i = 1; i <= 72; i++) z[$1,i] = $(i + 1)}
	END {
		mn = 1; ok = (NR == 3);
		for (n = 4; n <= 6; n += 2) for (q = 1; q <= 2; q++) {
			tr = 0;
			for (i = 1; i <= 6; i++) for (j = 1; j <= 6; j++) {k = 2 * (6 * (i - 1) + j - 1) + q; a[i,j] = z[n,k] - z[0,k]; if (i == j) tr += a[i,j]}
			if (!(tr > 0)) ok = 0;
			# Cholesky の対角 (ログの桁の丸めの分 1e-5 trace を足しておく)
			for (j = 1; j <= 6; j++) {
				d = a[j,j] + (1e-5 * tr); for (k = 1; k < j; k++) d -= l[j,k] * l[j,k];
				if (d / tr < mn) mn = d / tr;
				if (!(d > 0)) {ok = 0; d = tr}
				l[j,j] = sqrt(d);
				for (i = j + 1; i <= 6; i++) {t = a[i,j]; for (k = 1; k < j; k++) t -= l[i,k] * l[j,k]; l[i,j] = t / l[j,j]}
			}
		}
		printf "%-24s min pivot/trace=%.2e -> %s (> 0 : dR, dX for 6 loops, 2 meshes)\n", "mrod passive (coarse)", mn, ok ? "OK" : "NG"; exit ok ? 0 : 1
	}' "$WORK/mb_9.txt" || status=1
# (9b) Lorentz 極の共振より上 (μr = -31.1 - 8.9j) : インダクタンスは負にもなるが、棒の分の ΔR は半正定値のまま
[ "$(awk '$1 == 0 {n++} END {print n + 0}' "$WORK/mb_9.txt")" = 1 ] || status=1
sed 's/^mrod = .*/mrod = 0 0 -15 0 0 15 1 0 4 12 2 101 0 1 lorentz 5e5 100 2.5e5/' "$MR" > "$WORK/mb_l.peec"
cp "$WORK/mb_l.peec" "$MR"
mbz L 11 12 13 14 15 16 21 22 23 24 25 26 31 32 33 34 35 36 41 42 43 44 45 46 51 52 53 54 55 56 61 62 63 64 65 66 >> "$WORK/mb_9.txt"
awk '
	{for (i = 1; i <= 72; i++) z[$1,i] = $(i + 1)}
	END {
		mn = 1; tr = xl = 0; ok = 1;
		for (i = 1; i <= 6; i++) for (j = 1; j <= 6; j++) {k = 2 * (6 * (i - 1) + j) - 1; a[i,j] = z["L",k] - z[0,k]; if (i == j) {tr += a[i,j]; xl += z["L",k+1] - z[0,k+1]}}
		if (!(tr > 0)) ok = 0;
		for (j = 1; j <= 6; j++) {
			d = a[j,j] + (1e-5 * tr); for (k = 1; k < j; k++) d -= l[j,k] * l[j,k];
			if (d / tr < mn) mn = d / tr;
			if (!(d > 0)) {ok = 0; d = tr}
			l[j,j] = sqrt(d);
			for (i = j + 1; i <= 6; i++) {t = a[i,j]; for (k = 1; k < j; k++) t -= l[i,k] * l[j,k]; l[i,j] = t / l[j,j]}
		}
		printf "%-24s min pivot/trace=%.2e, tr dX/tr dR=%.3f -> %s (> 0 : dR for 6 loops)\n", "mrod passive (mu\047 < 0)", mn, xl / tr, ok ? "OK" : "NG"; exit ok ? 0 : 1
	}' "$WORK/mb_9.txt" || status=1
# (10) 短い棒 (長さ 2、μr = 1000) と半径 1.5 の同軸ループ (中央 z = 0、端 z = 1.5)。値は軸対称の表面電流の積分方程式 (mball.peec の先頭)。
# 3 番目は中央を 1.1e-4 のすき間で 2 つに割った棒 (すき間の起磁力は反磁界の 1/1000 以下なので同じ値。軸の分割が足りないと数割大きくなる)
for z in 0 1.5; do
	for b in '' 'mrod = 0 0 -1 0 0 1 1 0 6 24 4 1000'; do
		sed -e "s/^mball = .*/$b/" -e '/^helix = 0 0 -0.7/d; /^resistor = 4/d; /^port = 3/d' -e "s/^helix = 0 0 0.4/helix = 0 0 $z/; s/ 1.3018587 0 0.4 / 1.5021446 0 $z /" "$SRC/mball.peec" > "$MR"
		mbz $z
	done
done > "$WORK/mb_a.txt"
grep -c 'much longer' "$log" >> "$WORK/mb_long.txt" || true
sed -e 's/^mball = .*/mrod = 0 0 -1 0 0 -5.5e-5 1 0 4 20 3 1000\nmrod = 0 0 5.5e-5 0 0 1 1 0 4 20 3 1000/' -e '/^helix = 0 0 -0.7/d; /^resistor = 4/d; /^port = 3/d' \
	-e "s/^helix = 0 0 0.4/helix = 0 0 0/; s/ 1.3018587 0 0.4 / 1.5021446 0 0 /" "$SRC/mball.peec" > "$MR"
mbz gap >> "$WORK/mb_a.txt"
awk '{x[NR] = $3} END {w = 2e3 * 4 * atan2(1, 1); a = (x[2] - x[1]) / w; b = (x[4] - x[3]) / w; c = (x[5] - x[1]) / w; printf "%.4e %.5e\n%.4e %.5e\n%.4e %.5e %.5e %.5e\n", (a / 3.4405e-6) - 1, a, (c / 3.4405e-6) - 1, c, (b / 5.1395e-7) - 1, a, b, c}' "$WORK/mb_a.txt" | mbchk "mrod short, high mu" 1.5e-2 3 || status=1
# (11) 薄い円板 (厚さ 0.002、μr = 1e6) の面内の一様な界 (半径 50 のループの中心、H = 1/2R) : ΔL = μ0 (16/3) a^3 H^2
: > "$WORK/mb_thin.txt"
for b in '' 'mrod = 0 -0.001 0 0 0.001 0 1 0 1 24 5 1e6'; do
	sed -e "s/^mball = .*/$b/" -e '/^helix = 0 0 -0.7/d; /^resistor = 4/d; /^port = 3/d' -e "s/^helix = 0 0 0.4/helix = 0 0 0/; s/ 1.3018587 0 0.4 / 50.071487 0 0 /" "$SRC/mball.peec" > "$MR"
	mbz x
	grep -c 'much longer' "$log" >> "$WORK/mb_thin.txt" || true
done | awk '{x[NR] = $3} END {PI = 4 * atan2(1, 1); y = (x[2] - x[1]) / (2e3 * PI); e = 4e-7 * PI * 16 / 3 / 1e4; printf "%.4e %.5e %.5e\n", (y / e) - 1, y, e}' | mbchk "mrod thin disc" 1.5e-2 1 || status=1
# (12) 平面波の中の球 (mball_field.peec) : 端子電圧の増分、近傍界 (外 3 点、中 1 点)、散乱・吸収断面積 = 磁気双極子
mbf="$SRC/mball_field.peec"
sed '/^mball/d' "$mbf" > "$MR"
run mb.peec
tr -d '\r' < "$WORK/pw.csv" | awk -F, 'NR == 2 {print "V0", $3, $4}' > "$WORK/mb_pw.txt"
cp "$mbf" "$MR"
run mb.peec
{
	tr -d '\r' < "$WORK/pw.csv" | awk -F, 'NR == 2 {print "V", $3, $4}'
	grep 'sigma_ext =' "$log" | tr -d ',' | awk '{for (i = 1; i < NF; i++) {if ($i == "sigma_scat") s = $(i+2); if ($i == "sigma_ext") e = $(i+2)} print "S", s, e}'
	tr -d '\r' < "$WORK/nearpw.csv" | awk -F, 'NR > 1 {$1 = "N"; print}'
} >> "$WORK/mb_pw.txt"
awk 'BEGIN {
		PI = 4 * atan2(1, 1); c0 = 299792458; mu = 4e-7 * PI; w = 2e6 * PI; k = w / c0; eta = mu * c0; a = 0.01;
		C[0] = 0.02; C[1] = -0.01; C[2] = 0.03; th = 50 * PI / 180; ph = 20 * PI / 180;
		R[0] = sin(th) * cos(ph); R[1] = sin(th) * sin(ph); R[2] = cos(th); E[0] = -sin(ph); E[1] = cos(ph); E[2] = 0;
		for (i = 0; i < 3; i++) {p = (i + 1) % 3; q = (i + 2) % 3; H[i] = -((R[p] * E[q]) - (R[q] * E[p])) / eta}
		# α = 4π a^3 (μ - 1)/(μ + 2)、μ = 10 - 3j
		v = 4 * PI * a * a * a; d = (12 * 12) + 9; ar = v * ((9 * 12) + 9) / d; ai = v * ((9 * 3) - (3 * 12)) / d;
		f = k * ((R[0] * C[0]) + (R[1] * C[1]) + (R[2] * C[2]));
		for (i = 0; i < 3; i++) {mr[i] = H[i] * ((ar * cos(f)) - (ai * sin(f))); mi[i] = H[i] * ((ar * sin(f)) + (ai * cos(f)))}
	}
	# 点 (X, Y, Z) の双極子のベクトルポテンシャル Ar + j Ai
	function vecpot(X, Y, Z,   r3, i, p, q) {
		D[0] = X - C[0]; D[1] = Y - C[1]; D[2] = Z - C[2]; rr = sqrt((D[0] * D[0]) + (D[1] * D[1]) + (D[2] * D[2])); r3 = rr * rr * rr; if (rr < a) r3 = a * a * a;
		for (i = 0; i < 3; i++) {p = (i + 1) % 3; q = (i + 2) % 3; Ar[i] = 1e-7 * ((mr[p] * D[q]) - (mr[q] * D[p])) / r3; Ai[i] = 1e-7 * ((mi[p] * D[q]) - (mi[q] * D[p])) / r3}
	}
	$1 == "V0" {v0r = $2; v0i = $3}
	$1 == "V" {
		n = 24; b = 0.015; sr = 0; si = 0;
		for (s = 0; s < n; s++) {
			t0 = 2 * PI * 0.9998 * s / n; t1 = 2 * PI * 0.9998 * (s + 1) / n; dx = b * (cos(t1) - cos(t0)); dy = b * (sin(t1) - sin(t0));
			for (g = -1; g <= 1; g++) {
				u = 0.5 + (g * 0.3872983346207417); wt = g ? (5 / 18) : (8 / 18); vecpot(C[0] + (b * cos(t0)) + (u * dx), C[1] + (b * sin(t0)) + (u * dy), C[2] + 0.004);
				sr += wt * ((Ar[0] * dx) + (Ar[1] * dy)); si += wt * ((Ai[0] * dx) + (Ai[1] * dy));
			}
		}
		# Voc = -∮ E・dl = jω ∮ A・dl
		er = -w * si; ei = w * sr; printf "%.4e Voc %.5e%+.5ej\n", sqrt((($2 - v0r - er) ^ 2) + (($3 - v0i - ei) ^ 2)) / sqrt((er * er) + (ei * ei)), $2 - v0r, $3 - v0i
	}
	$1 == "S" {
		printf "%.4e scattering cross section %s\n", ($2 / (k * k * k * k * ((ar * ar) + (ai * ai)) / (6 * PI))) - 1, $2;
		printf "%.4e absorption cross section %s\n", ($3 / (-k * ai)) - 1, $3
	}
	$1 == "N" {
		vecpot($2 + 0, $3 + 0, $4 + 0); f = k * ((R[0] * $2) + (R[1] * $3) + (R[2] * $4)); cf = cos(f); sf = sin(f); de = 0; ne = 0; dh = 0; nh = 0;
		sr = 0; si = 0; for (i = 0; i < 3; i++) {sr += mr[i] * D[i] / rr; si += mi[i] * D[i] / rr}
		for (i = 0; i < 3; i++) {
			xr = w * Ai[i]; xi = -w * Ar[i]; de += (($(5 + (2 * i)) - (E[i] * cf) - xr) ^ 2) + (($(6 + (2 * i)) - (E[i] * sf) - xi) ^ 2); ne += (xr * xr) + (xi * xi);
			if (rr < a) {d = 153 / 3; xr = H[i] * ((12 * cf) - (3 * sf)) / d; xi = H[i] * ((12 * sf) + (3 * cf)) / d}
			else {g = 4 * PI * rr * rr * rr; xr = (H[i] * cf) + (((3 * sr * D[i] / rr) - mr[i]) / g); xi = (H[i] * sf) + (((3 * si * D[i] / rr) - mi[i]) / g)}
			dh += (($(11 + (2 * i)) - xr) ^ 2) + (($(12 + (2 * i)) - xi) ^ 2); nh += (xr * xr) + (xi * xi)
		}
		printf "%.4e E at r = %.2f a\n%.4e H at r = %.2f a\n", sqrt(de / ne), rr / a, sqrt(dh / nh), rr / a
	}' "$WORK/mb_pw.txt" | mbchk "mball plane wave (dipole)" 3e-3 11 || status=1
# (13) 送受の相反 (離散化した後でも成り立つ) : 球、ループの線を囲む環状の芯、両方、分散のある球 (材料 1 種類 / 2 種類)、地板 1 枚・60 度のくさび、球に接する誘電体の基板。
#      窓が 2 つの芯。1 MHz と、環状の芯の循環 (変位電流) の分も効く 3 GHz
mbring=$(awk 'BEGIN {PI = 4 * atan2(1, 1); a = 2 * PI * 0.9998 * 10.5 / 24; for (s = -1; s <= 1; s += 2) printf " %.9g %.9g 0.034", 0.02 + (0.015 * cos(a)) - (s * 0.0012 * sin(a)), -0.01 + (0.015 * sin(a)) + (s * 0.0012 * cos(a))}')
# mbcore : ループの線の近くに置いた、分散のある U 形の芯 (mprism)
mbcore='mprism = 0.02 -0.01 0.02 1 0 0 0 1 0 0.008 0.004 20 0 2 5e5 18\nmpath = line -0.01 -0.008 0.01 -0.008 0.01 0.008 0.004 0.008 0.004 -0.002 -0.004 -0.002 -0.004 0.008 -0.01 0.008'
# mbwin : 窓が 2 つの芯。片方の窓をループの線が通る
mbwin='mprism = 0.018 0.005 0.034 0 1 0 0 0 1 0.004 0.002 200 0.1\nmpath = line -0.004 -0.004 0.012 -0.004 0.012 0.004 -0.004 0.004\nmpath = hole\nmpath = line -0.002 -0.002 0.002 -0.002 0.002 0.002 -0.002 0.002\nmpath = hole\nmpath = arc 0.007 0 0.0025 0 360 12'
for b in '&' "mrod =$mbring 0.004 0.0025 2 16 2 200 0.1" "&\nmrod =$mbring 0.004 0.0025 2 16 2 200 0.1" 'mball = 0.02 -0.01 0.03 0.01 3 20 0 2 5e5 18' "mball = 0.02 -0.01 0.03 0.01 3 20 0 2 5e5 18\nmrod =$mbring 0.004 0.0025 2 16 2 200 0.1" \
         "&\nmrod =$mbring 0.004 0.0025 2 16 2 200 0.1\ngroundplane = 0.015" "&\nmrod =$mbring 0.004 0.0025 2 16 2 200 0.1\ngroundplane = 0.015\ngroundplane = normal 0.8660254037844386 0 -0.5 -0.04" \
         "&\nmrod =$mbring 0.004 0.0025 2 16 2 200 0.1\ncapacitance = 1\ndielectric = -0.01 -0.04 0.015 0.06 0 0 0 0.06 0 0.005 4.4 3 3 1 0.02" \
         "$mbcore" "$mbcore\ngroundplane = 0.015\ngroundplane = normal 0.8660254037844386 0 -0.5 -0.04" "$mbwin" "&\n$mbwin\ngroundplane = 0.015"; do
	sed "s/^mball.*/$b/; s/^frequency = .*/frequency = 1e6 3e9 1/; /^nearfield/d; s/^farfield = .*/farfield = 18 18/" "$mbf" > "$MR"
	run mb.peec
	{ tr -d '\r' < "$WORK/pw.csv" | awk -F, 'NR > 1 {print "V", $2, $3, $4}'; tr -d '\r' < "$WORK/far.csv" | awk -F, '($2 == 50) && ($3 == 20) {print "F", $1, $6, $7}'; } |
		awk '$1 == "V" {k = $2 + 0; vr[k] = $3; vi[k] = $4}
		$1 == "F" {k = $2 + 0; s = 1e-7 * 8 * atan2(1, 1) * k; er = $4 / s; ei = -$3 / s; printf "%.4e f=%g Voc=%.6e%+.6ej\n", sqrt(((vr[k] - er) ^ 2) + ((vi[k] - ei) ^ 2)) / sqrt((er * er) + (ei * ei)), k, vr[k], vi[k]}'
done | mbchk "mrod reciprocity" 1e-7 24 || status=1
# (14) 環状の芯を通る線 (1 A) : 芯の中の H = I/2πρ (μr によらない)、軸上の E の増分 = -jω (磁束の輪の A)
#      同じ形を mprism (36 角) でも。A = μ0 (μr - 1) I/4π [asinh(ζ/ri) - asinh(ζ/ro)]、ζ = 芯の両端面からの距離
for b in '' 'mrod = 0 0 -0.012  0 0 -0.002  0.02 0.01  2 24 2  30 0.2' \
         'mprism = 0 0 -0.012  1 0 0  0 1 0  0.01 0.005  30 0.2\nmpath = arc 0 0 0.02 0 360 36\nmpath = hole\nmpath = arc 0 0 0.01 0 360 36'; do
	b=$(printf "$b")
	{
		printf 'OpenPEEC 1 0\ntitle = toroid field\nnode = 1 0 0 -4\nnode = 2 1e-4 0 -4\nwire = 0 0 -4 0 0 -0.1 1e-4 5.8e7 8\nwire = 0 0 -0.1 0 0 0.1 1e-4 5.8e7 80\nwire = 0 0 0.1 0 0 4 1e-4 5.8e7 8\n'
		printf 'wire = 0 0 4 4 0 4 1e-4 5.8e7 1\nwire = 4 0 4 4 0 -4 1e-4 5.8e7 1\nwire = 4 0 -4 1e-4 0 -4 1e-4 5.8e7 1\n%s\n' "$b"
		printf 'nearfield = 0 0 0.0043 0 0 0.0043 0 0 0\nnearfield = 0.015 0.002 -0.006 0.015 0.002 -0.006 0 0 0\nport = 1 2 50\nfrequency = 1e6 1e6 0\nend\n'
	} > "$MR"
	run mb.peec
	tr -d '\r' < "$WORK/near.csv" | sed 1d
done | awk -F, 'function ash(x) {return log(x + sqrt((x * x) + 1))}
	NR == 1 {er = $9; ei = $10}
	NR == 3 || NR == 5 {w = 8e6 * atan2(1, 1); z1 = 0.0063; z2 = 0.0163; g = 1e-7 * (ash(z2 / 0.01) - ash(z2 / 0.02) - ash(z1 / 0.01) + ash(z1 / 0.02)); xr = -w * 6 * g; xi = -w * 29 * g;
		printf "%.4e E=%.5e%+.5ej\n", sqrt((($9 - er - xr) ^ 2) + (($10 - ei - xi) ^ 2)) / sqrt((xr * xr) + (xi * xi)), $9 - er, $10 - ei}
	NR == 4 || NR == 6 {r2 = (0.015 ^ 2) + (0.002 ^ 2); h = 1 / (8 * atan2(1, 1) * r2); printf "%.4e H=(%.5f %.5f)\n", sqrt((($11 + (0.002 * h)) ^ 2) + (($13 - (0.015 * h)) ^ 2) + ($12 ^ 2) + ($14 ^ 2)) / (h * sqrt(r2)), $11, $13}' |
	mbchk "mrod toroid field" 3e-3 4 || status=1
# (15) 場の出力を付けても回路の値は変わらない (解き方が変わる分の丸めだけ)。場の出力はスレッド数によらず、SPICE の出力にも磁性体の分が入る
mbbad=''
for b in '&' '&\nmrod = 0.06 0 0 0.07 0 0 0.004 0.0025 2 12 2 200 0.1' 'mball = 0.02 -0.01 0.03 0.01 3 20 0 2 5e5 18' '&\ngroundplane = 0.015' '&\ncapacitance = 1\ndball = 0.02 -0.01 0.03 0.01 2 12 0.05\ndielectric = -0.01 -0.04 0.015 0.06 0 0 0 0.06 0 0.005 4.4 2 2 1 0.02' "$mbcore" "&\n$mbwin"; do
	for t in 1 4 0; do
		sed "s/^mball.*/$b/" "$mbf" > "$MR"
		if [ $t = 0 ]; then sed '/^nearfield/d; /^farfield/d; /^planewave/d' "$MR" > "$WORK/mb_a.peec"; cp "$WORK/mb_a.peec" "$MR"; fi
		(cd "$WORK" && "$PEEC" -n $((t + (t == 0))) mb.peec > /dev/null)
		tr -d '\r' < "$csv" | sed 1d > "$WORK/mb_z$t.csv"
		if [ $t != 0 ]; then cat "$csv" "$WORK/near.csv" "$WORK/nearpw.csv" "$WORK/far.csv" "$WORK/farpw.csv" "$WORK/pw.csv" > "$WORK/mb_f$t.csv"; fi
	done
	cmp -s "$WORK/mb_f1.csv" "$WORK/mb_f4.csv" || mbbad="$mbbad threads"
	paste -d, "$WORK/mb_z0.csv" "$WORK/mb_z1.csv" | awk -F, '{d = sqrt((($3 - $10) ^ 2) + (($4 - $11) ^ 2)) / sqrt(($3 ^ 2) + ($4 ^ 2)); if (!(d < 1e-8)) bad = 1} END {exit bad}' || mbbad="$mbbad zin"
done
for k in 0 1; do
	sed "s/^mball.*/mball = 0.02 -0.01 0.03 0.01 3 10/; s/^title/spice = 1\ntitle/" "$mbf" > "$MR"
	if [ $k = 0 ]; then sed '/^nearfield/d; /^farfield/d; /^planewave/d' "$MR" > "$WORK/mb_a.peec"; cp "$WORK/mb_a.peec" "$MR"; fi
	run mb.peec
	grep -v '^\*' "$WORK/peec.cir" | tr -d '\r' | tr '=' ' ' > "$WORK/mb_c$k.txt"
done
paste -d' ' "$WORK/mb_c0.txt" "$WORK/mb_c1.txt" | awk '{h = NF / 2; for (i = 1; i <= h; i++) if ($i != $(i+h)) {d = $i - $(i+h); if (d < 0) d = -d; s = ($i + 0 < 0) ? -$i : $i + 0; if (!(d <= 1e-8 * s)) bad = 1}} END {exit bad || (NR < 10)}' || mbbad="$mbbad spice"
if [ -z "$mbbad" ]; then
	printf "%-24s -> OK (same Zin and netlist with field output, -n 1 = -n 4)\n" "mball field noop"
else
	printf "%-24s -> NG (%s)\n" "mball field noop" "$mbbad" >&2
	status=1
fi
# (16) 地板の上の球 (mball_ground.peec) : 地板 1 枚と平行な 2 枚。鏡像を含む多重極の級数
for g in '&' '&\ngroundplane = 0.8'; do
	for b in '' '&'; do
		sed -e "s/^groundplane = 0/$g/" -e "s/^mball = .*/$b/" "$SRC/mball_ground.peec" > "$MR"
		mbz x
	done
done | awk '
	{x[NR] = $3}
	function pn1(c, n,   k, p0, p1, t, d0, d1) {
		p0 = 1; p1 = c; d0 = 0; d1 = 1;
		for (k = 2; k <= n; k++) {t = (((2 * k - 1) * c * p1) - ((k - 1) * p0)) / k; p0 = p1; p1 = t; t = d0 + ((2 * k - 1) * p0); d0 = d1; d1 = t}
		return sqrt(1 - (c * c)) * d1
	}
	# 中心から z にある多重極 (par = 1 なら上下に写したもの) の展開
	function trans(z, par,   n, k, d) {
		d = (z < 0) ? -z : z;
		for (n = 1; n <= N; n++) for (k = 1; k <= N; k++) T[n,k] += bc[n+k,k] / (d ^ (n + k + 1)) * ((((z > 0) ? k : n) + (par ? k : 0)) % 2 ? -1 : 1)
	}
	function wave(z, sg,   n, u, R) {
		u = z - zb; R = sqrt((b * b) + (u * u));
		for (n = 1; n <= N; n++) A[n] += sg * (b / R) * pn1(u / R, n) / (2 * n * (R ^ n))
	}
	END {
		PI = 4 * atan2(1, 1); mu0 = 4e-7 * PI; N = 24; a = 0.35; zb = 0.4; zl = 0.5; b = 0.45; m = 30;
		for (n = 0; n <= 2 * N; n++) {bc[n,0] = 1; for (k = 1; k <= n; k++) bc[n,k] = bc[n-1,k-1] + ((k < n) ? bc[n-1,k] : 0)}
		for (q = 0; q < 2; q++) {
			K = q ? 60 : 0; D = 1.6 * q;
			for (n = 1; n <= N; n++) {A[n] = B[n] = 0; for (k = 1; k <= N; k++) T[n,k] = 0}
			for (i = -K; i <= K; i++) {wave(zl + (i * D), 1); wave(-zl + (i * D), -1); if (i != 0) trans(i * D, 0); trans((-2 * zb) + (i * D), 1)}
			for (it = 0; it < 60; it++) {
				for (n = 1; n <= N; n++) {t = A[n]; for (k = 1; k <= N; k++) t += T[n,k] * B[k]; C[n] = -n * (a ^ (2 * n + 1)) * (m - 1) / ((n * m) + n + 1) * t}
				for (n = 1; n <= N; n++) B[n] = C[n]
			}
			L = 0; for (n = 1; n <= N; n++) L -= 4 * PI * mu0 * A[n] * B[n];
			y = (x[(2 * q) + 2] - x[(2 * q) + 1]) / (2e4 * PI);
			printf "%.4e %.5e %.5e\n", (y / L) - 1, y, L
		}
	}' | mbchk "mball ground (series)" 5e-3 2 || status=1
# (17) 地板 = 鏡像を実物で置いた地板なしの回路 : (a) 芯を貫いて地板に落ちる回路 (2 倍の回路の 1/2)、(b) 60 度のくさび (6 組)。Zin と近傍界
mbgnd() {	# <a|b> <1 = 地板、0 = 実物の鏡像> <磁性体の有無>
	awk -v c="$1" -v gp="$2" -v on="$3" '
	function rot(k, x, z,   t, u, v, a) {	# くさびの 6 個の写し : k が奇数なら反射、交線は x = -4、z = 0
		a = atan2(0, -1) / 3; x += 4; if (k % 2) z = -z; t = 2 * a * int(k / 2); u = (x * cos(t)) - (z * sin(t)); v = (x * sin(t)) + (z * cos(t)); X = u - 4; Z = v
	}
	function wire(x1, y1, z1, x2, y2, z2, n) {printf "wire = %.9g %.9g %.9g %.9g %.9g %.9g 1e-3 5.8e7 %d\n", x1, y1, z1, x2, y2, z2, n}
	BEGIN {
		print "OpenPEEC 1 0\ntitle = mirror";
		if (c == "a") {
			print "node = 1 0 0 1.5\nnode = 2 0.02 0 1.5"; if (gp) print "groundplane = 0\nnode = 0 0 0 0\nnode = 0 3 0 0"; else print "resistor = 2 0 1\nresistor = 3 4 1e-9\nnode = 3 0 0 -1.5\nnode = 4 0.02 0 -1.5";
			for (s = 1; s >= (gp ? 1 : -1); s -= 2) {
				wire(0, 0, 0, 0, 0, s * 1.5, 6); wire(0.02, 0, s * 1.5, 3, 0, s * 1.5, 4); wire(3, 0, s * 1.5, 3, 0, 0, 3);
				if (on) printf "mrod = 0 0 %g 0 0 %g 0.5 0.25 2 16 2 200 0.05\nmball = 1.5 0.5 %g 0.4 2 30\n", s * 0.1, s * 0.4, s * 0.7
			}
			print "port = 1 2 50"
		}
		else {
			if (gp) printf "groundplane = 0\ngroundplane = normal %.12g 0 -0.5 %.12g\n", sqrt(0.75), -4 * sqrt(0.75);
			np = split("1.5 0 1 0 1.5 1.4 -1.5 0 1.2 0 -1.5 0.6 1.5 -0.02 1", q, " ");
			for (k = 0; k < (gp ? 1 : 6); k++) {
				for (i = 1; i + 5 <= np; i += 3) {rot(k, q[i], q[i+2]); x1 = X; z1 = Z; rot(k, q[i+3], q[i+5]); wire(x1, q[i+1], z1, X, q[i+4], Z, 2)}
				rot(k, q[1], q[3]); printf "node = %d %.9g %.9g %.9g\n", (2 * k) + 1, X, q[2], Z; rot(k, q[13], q[15]); printf "node = %d %.9g %.9g %.9g\n", (2 * k) + 2, X, q[14], Z;
				printf "port = %d %d 50\nresistor = %d 0 1\nexcitation = %d %d\n", (2 * k) + 1, (2 * k) + 2, (2 * k) + 2, k + 1, (k % 2) ? -1 : 1;
				rot(k, 0.1, 0.9); if (on) printf "mball = %.9g 0.2 %.9g 0.6 3 20 0.1\n", X, Z
			}
		}
		print "nearfield = 0.9 0.35 0.75 0.9 0.35 0.75 0 0 0\nnearfield = 0.36 0.05 0.25 0.36 0.05 0.25 0 0 0\nfrequency = 1e4 1e4 0\nend"
	}'
}
for c in a b; do
	for g in 1 0; do
		for o in 0 1; do
			mbgnd $c $g $o > "$MR"
			run mb.peec
			if [ $c = b ] && [ $g = 0 ]; then
				# Z = Σ ± Z1j
				for k in 1 2 3 4 5 6; do awk -v k="Z1$k" '$0 == k {f = 1; next} f && (++n == 2) {print $2, $3; exit}' "$log"; done | awk '{s = (NR % 2) ? 1 : -1; r += s * $1; x += s * $2} END {printf "Z %.9e %.9e\n", r, x}'
			else
				awk -F, -v h="$c$g" 'NR == 2 {s = (h == "a0") ? 0.5 : 1; printf "Z %.9e %.9e\n", s * $3, s * $4}' "$csv"
			fi
			tr -d '\r' < "$WORK/near.csv" | awk -F, 'NR > 1 {printf "E"; for (i = 5; i <= 10; i++) printf " %s", $i; printf "\nH"; for (i = 11; i <= 16; i++) printf " %s", $i; print ""}'
		done
	done
done | awk '
	{i = (NR - 1) % 5; j = int((NR - 1) / 5) % 4; nf[i] = NF; tag[i] = $1; for (k = 2; k <= NF; k++) v[i,j,k] = $k + 0}
	(NR % 20) == 0 {
		for (i = 0; i < 5; i++) {
			d = e = 0;
			for (k = 2; k <= nf[i]; k++) {g = v[i,1,k] - v[i,0,k]; r = v[i,3,k] - v[i,2,k]; d += (g - r) ^ 2; e += r ^ 2}
			printf "%.4e %s d=%.4e\n", (e > 0) ? sqrt(d / e) : 1, tag[i], sqrt(e)
		}
	}' | mbchk "mrod ground = mirror" 2e-4 10 || status=1
# (18) 誘電率と透磁率の両方を持つ球 (mball_diel.peec) : 電気双極子 + 磁気双極子。ε = μ なら後方散乱は 0
for c in '10 0.3 10 0.3' '10 0.3 4 0.1'; do
	set -- $c
	sed "s/^mball = .*/mball = 0.02 -0.01 0.03 0.01 5 $3 $4/; s/^dball = .*/dball = 0.02 -0.01 0.03 0.01 8 $1 $2/" "$SRC/mball_diel.peec" > "$MR"
	run mb.peec
	echo "P $c"
	grep 'sigma_ext =' "$log" | tr -d ',' | awk '{for (i = 1; i < NF; i++) {if ($i == "sigma_scat") s = $(i+2); if ($i == "sigma_ext") e = $(i+2)} print "S", s, e}'
	tr -d '\r' < "$WORK/farpw.csv" | awk -F, '($2 == 50) && ($3 == 20) {print "B", $6, $7} ($2 == 130) && ($3 == 200) {print "F", $6, $7}'
	tr -d '\r' < "$WORK/nearpw.csv" | awk -F, 'NR == 2 {$1 = "N"; print}'
done | awk '
	BEGIN {
		PI = 4 * atan2(1, 1); w = 2e6 * PI; k = w / 299792458; mu0 = 4e-7 * PI; eta = mu0 * 299792458; v = 4 * PI * 1e-6;
		th = 50 * PI / 180; ph = 20 * PI / 180; R[0] = sin(th) * cos(ph); R[1] = sin(th) * sin(ph); R[2] = cos(th); E[0] = -sin(ph); E[1] = cos(ph); E[2] = 0;
		for (i = 0; i < 3; i++) {p = (i + 1) % 3; q = (i + 2) % 3; H[i] = -((R[p] * E[q]) - (R[q] * E[p])) / eta}
	}
	# 4π a^3 (x - 1)/(x + 2)、x = e (1 - j t) -> CR + j CI
	function clm(e, t,   a, b, c, d) {b = -e * t; a = e - 1; c = e + 2; d = (c * c) + (b * b); CR = v * ((a * c) + (b * b)) / d; CI = v * ((b * c) - (a * b)) / d}
	$1 == "P" {clm($2, $3); er = CR; ei = CI; clm($4, $5); mr = CR; mi = CI; g = k * k / (4 * PI); fw = g * sqrt(((er + mr) ^ 2) + ((ei + mi) ^ 2)); bw = g * sqrt(((er - mr) ^ 2) + ((ei - mi) ^ 2))}
	$1 == "S" {
		printf "%.4e scattering cross section\n", ($2 / ((k ^ 4) * ((er ^ 2) + (ei ^ 2) + (mr ^ 2) + (mi ^ 2)) / (6 * PI))) - 1;
		printf "%.4e extinction cross section\n", ($3 / (-k * (ei + mi))) - 1
	}
	$1 == "B" {printf "%.4e backward %.4e\n", (sqrt(($2 ^ 2) + ($3 ^ 2)) - bw) / fw, sqrt(($2 ^ 2) + ($3 ^ 2))}
	$1 == "F" {printf "%.4e forward %.4e\n", (sqrt(($2 ^ 2) + ($3 ^ 2)) / fw) - 1, sqrt(($2 ^ 2) + ($3 ^ 2))}
	$1 == "N" {
		D[0] = $2 - 0.02; D[1] = $3 + 0.01; D[2] = $4 - 0.03; r = sqrt((D[0] ^ 2) + (D[1] ^ 2) + (D[2] ^ 2)); for (i = 0; i < 3; i++) D[i] /= r;
		f = k * ((R[0] * 0.02) - (R[1] * 0.01) + (R[2] * 0.03)); c = cos(f); s = sin(f); f = k * ((R[0] * $2) + (R[1] * $3) + (R[2] * $4)); cf = cos(f); sf = sin(f);
		qr = (er * c) - (ei * s); qi = (er * s) + (ei * c); nr = (mr * c) - (mi * s); ni = (mr * s) + (mi * c); g = 4 * PI * r * r * r; de = ne = dh = nh = 0;
		ue = (E[0] * D[0]) + (E[1] * D[1]) + (E[2] * D[2]); uh = (H[0] * D[0]) + (H[1] * D[1]) + (H[2] * D[2]);
		for (i = 0; i < 3; i++) {
			p = (i + 1) % 3; q = (i + 2) % 3; x = ((3 * ue * D[i]) - E[i]) / g; y = w * mu0 * ((H[p] * D[q]) - (H[q] * D[p])) / (4 * PI * r * r); z = ((3 * uh * D[i]) - H[i]) / g;
			de += (($(5 + (2 * i)) - (E[i] * cf) - (x * qr) - (y * ni)) ^ 2) + (($(6 + (2 * i)) - (E[i] * sf) - (x * qi) + (y * nr)) ^ 2); ne += (x * x) * ((qr * qr) + (qi * qi));
			dh += (($(11 + (2 * i)) - (H[i] * cf) - (z * nr)) ^ 2) + (($(12 + (2 * i)) - (H[i] * sf) - (z * ni)) ^ 2); nh += (z * z) * ((nr * nr) + (ni * ni))
		}
		printf "%.4e near E\n%.4e near H\n", sqrt(de / ne), sqrt(dh / nh)
	}' | mbchk "ball eps + mu (dipoles)" 5e-3 12 || status=1
# (19) 環状の芯を通る誘電体の角棒 (εr = 1e6、分極電流だけが芯を貫く) + 導体の帰路 : ΔL = μ0 (μr - 1) h ln(ro/ri)/2π
for b in '' 'mrod = 0 0 0.03 0 0 0.05 0.04 0.02 3 24 3 200'; do
	{
		printf 'OpenPEEC 1 0\ntitle = brick through a core\ncapacitance = 1\ndielectric = -0.005 -0.005 0 0.01 0 0 0 0.01 0 0.08 1e6 2 2 8\nnode = 1 1 0 0.0401\nnode = 2 1 0 0.0399\n'
		printf 'wire = 0 0 0.08 0 0 0.6 1e-3 5.8e7 4\nwire = 0 0 0.6 1 0 0.6 1e-3 5.8e7 2\nwire = 1 0 0.6 1 0 0.0401 1e-3 5.8e7 2\nwire = 1 0 0.0399 1 0 -0.52 1e-3 5.8e7 2\nwire = 1 0 -0.52 0 0 -0.52 1e-3 5.8e7 2\nwire = 0 0 -0.52 0 0 0 1e-3 5.8e7 4\n%s\nport = 1 2 50\nfrequency = 1e5 1e5 0\nend\n' "$b"
	} > "$MR"
	mbz x
done | awk '{r[NR] = $2; x[NR] = $3} END {e = 4e-7 * 199 * 0.02 * log(2) / 2; y = (x[2] - x[1]) / (8e5 * atan2(1, 1)); printf "%.4e %.6e %.6e\n", (y / e) - 1, y, e}' | mbchk "mrod brick through core" 5e-3 1 || status=1
# (20) ネットリスト : L・K は磁性体だけ、C は誘電体だけの回路と一致する
mbbad=''
for k in 0 1 2; do
	b="mball = 0.02 -0.01 0.03 0.01 3 10\ndball = 0.02 -0.01 0.03 0.01 3 12"
	if [ $k = 1 ]; then b="${b%%\\n*}"; fi
	if [ $k = 2 ]; then b="${b##*\\n}"; fi
	sed "s/^mball.*/$b/; s/^title/spice = 1\ncapacitance = 1\ntitle/; /^nearfield/d; /^farfield/d; /^planewave/d" "$mbf" > "$MR"
	run mb.peec
	tr -d '\r' < "$WORK/peec.cir" | grep '^[LK]' > "$WORK/mb_l$k.txt"
	tr -d '\r' < "$WORK/peec.cir" | grep '^C' > "$WORK/mb_c$k.txt"
	[ -s "$WORK/mb_l$k.txt" ] && [ -s "$WORK/mb_c$k.txt" ] || mbbad="$mbbad empty$k"
done
cmp -s "$WORK/mb_l0.txt" "$WORK/mb_l1.txt" || mbbad="$mbbad L"
cmp -s "$WORK/mb_c0.txt" "$WORK/mb_c2.txt" || mbbad="$mbbad C"
if cmp -s "$WORK/mb_l0.txt" "$WORK/mb_l2.txt" || cmp -s "$WORK/mb_c0.txt" "$WORK/mb_c1.txt"; then mbbad="$mbbad no-effect"; fi
if [ -z "$mbbad" ]; then
	printf "%-24s -> OK (L, K = magnetic only, C = dielectric only)\n" "mball + dball netlist"
else
	printf "%-24s -> NG (%s)\n" "mball + dball netlist" "$mbbad" >&2
	status=1
fi
# (21) 空隙付きの C 形と E 形の芯 (mcore.peec) : 独立な体積積分方程式 (tools/vie_core.py) の ΔL
mcp='0 0 0.012 0 0.012 0.005 0.009 0.005 0.009 0.003 0.003 0.003 0.003 0.009 0.009 0.009 0.009 0.007 0.012 0.007 0.012 0.012 0 0.012'
for c in E C; do
	for m in 0 10 1000; do
		if [ $c = E ]; then sed 's/^mprism = \(.*\) 1000$/mprism = \1 '"$m/" "$SRC/mcore.peec" > "$WORK/mb_a.peec"
		else
			sed "/^wire/d; /^mpath/d; /^node/d; s/^mprism = \(.*\) 1000\$/mprism = \1 $m\nmpath = line $mcp/" "$SRC/mcore.peec" | sed '/^end/d' > "$WORK/mb_a.peec"
			awk 'BEGIN {n = split("6 6 1.505 6 6 8 -4 6 8 -4 6 -5 6 6 -5 6 6 1.495", x, " "); for (i = 1; i + 5 <= n; i += 3) printf "wire = %ge-3 %ge-3 %ge-3 %ge-3 %ge-3 %ge-3 1e-5 5.8e7 6\n", x[i], x[i+1], x[i+2], x[i+3], x[i+4], x[i+5];
				print "node = 1 6e-3 6e-3 1.505e-3\nnode = 2 6e-3 6e-3 1.495e-3\nend"}' >> "$WORK/mb_a.peec"
		fi
		if [ $m = 0 ]; then sed '/^mprism/d; /^mpath/d' "$WORK/mb_a.peec" > "$MR"; else cp "$WORK/mb_a.peec" "$MR"; fi
		mbz $c
	done
done | awk 'BEGIN {split("7.216e-9 2.726e-8 4.441e-9 3.348e-8", e, " ")} {k = (NR - 1) % 3; if (k == 0) a = $3; else {n++; y = ($3 - a) / (8e6 * atan2(1, 1)); printf "%.4e %s %.5e %.5e\n", (y / e[n]) - 1, $1, y, e[n]}}' |
	mbchk "mprism C / E cores" 1.5e-2 4 || status=1
# (22) 小さい立方体 (辺 10 mm、μr = 1e6) の分極率 α = m/(H V) : 完全導体の立方体の電気的な分極率 3.6442 (文献値)。面に垂直・対角の向き
#      辺の数の少ない円柱 (半径 5 mm、12 角) は、同じ角柱になる mrod と比べる (円弧の面積の補正。1 周 / 半周 2 本)
for c in '0 0 1 c' '55 30 2 c' '90 0 2 r' '90 0 2 1' '90 0 2 2'; do
	set -- $c
	mbh='mprism = 0 0 0 1 0 0 0 1 0 0.01 0.00125 1e6'
	case $4 in
	c) mbh='mprism = 0 0 0 1 0 0 0 1 0 0.01 0.00125 1e6\nmpath = line 0 0 0.01 0 0.01 0.01 0 0.01' ;;
	r) mbh='mrod = 0 0 0 0 0 0.01 0.005 0 10 12 6 1e6' ;;
	1) mbh="$mbh\nmpath = arc 0 0 0.005 0 360 12" ;;
	2) mbh="$mbh\nmpath = arc 0 0 0.005 360 180 6\nmpath = arc 0 0 0.005 180 0 6" ;;
	esac
	{
		printf 'OpenPEEC 1 0\ntitle = cube\nnode = 1 0.3 0 0\nnode = 2 0.3003 0 0\nwire = 0.3 0 0 0.3003 0 0 1e-5 5.8e7 1\nport = 1 2 50\n'
		printf "$mbh\\n"
		printf 'planewave = %s %s %s 1\nfarfield = 18 18\nfrequency = 1e6 1e6 0\nend\n' "$1" "$2" "$3"
	} > "$MR"
	run mb.peec
	grep 'sigma_ext =' "$log" | tr -d ',' | awk '{for (i = 1; i < NF; i++) if ($i == "sigma_scat") s = $(i+2); p = 4 * atan2(1, 1); k = 2e6 * p / 299792458; print sqrt(6 * p * s) / (k * k * 1e-6)}'
done | awk 'NR <= 2 {printf "%.4e cube alpha=%.5f\n", ($1 / 3.6442) - 1, $1} NR == 3 {r = $1} NR > 3 {printf "%.4e cylinder alpha=%.5f %.5f\n", ($1 / r) - 1, $1, r}' |
	mbchk "mprism cube (literature)" 1e-2 4 || status=1
# (23) 狭い空隙の環 (半径 12 〜 20 mm、厚さ 6 mm、空隙 3 μm、辺長 4 mm) : 1/ΔL = [2π/(μr h ln(ro/ri)) + Σg/A]/μ0。空隙 1 つ (1 個の C 形) と 2 つ (半環 2 個)
mbarc() { awk -v g=3e-6 -v a="$1" -v b="$2" -v n="$3" 'function as(x) {return atan2(x, sqrt(1 - (x * x))) * 45 / atan2(1, 1)} BEGIN {o = as(g / 0.04); i = as(g / 0.024);
	printf "mpath = arc 0 0 0.02 %.12g %.12g %d\nmpath = arc 0 0 0.012 %.12g %.12g %d\n", a + o, b - o, n, b - i, a + i, n}'; }
for m in 0 1e3 1e6; do
	for k in 1 2; do
		{
			printf 'OpenPEEC 1 0\ntitle = gapped ring\nnode = 1 0 0 0.0101\nnode = 2 0 0 0.0099\nwire = 0 0 0.0101 0 0 0.03 1e-4 5.8e7 3\nwire = 0 0 0.03 0.04 0 0.03 1e-4 5.8e7 4\nwire = 0.04 0 0.03 0.04 0 -0.03 1e-4 5.8e7 8\n'
			printf 'wire = 0.04 0 -0.03 0 0 -0.03 1e-4 5.8e7 4\nwire = 0 0 -0.03 0 0 0.0099 1e-4 5.8e7 6\nport = 1 2 50\nfrequency = 1e6 1e6 0\n'
			mbh="mprism = 0 0 -0.003 1 0 0 0 1 0 0.006 0.004 $m"
			if [ $m != 0 ] && [ $k = 1 ]; then echo "$mbh"; mbarc 180 540 24; fi
			if [ $m != 0 ] && [ $k = 2 ]; then echo "$mbh"; mbarc 0 180 12; echo "$mbh"; mbarc 180 360 12; fi
			echo end
		} > "$MR"
		mbz "$m $k"
	done
done | awk '$1 == 0 {a = $4} $1 > 0 {y = ($4 - a) / (8e6 * atan2(1, 1)); e = 4e-7 * 4 * atan2(1, 1) / ((8 * atan2(1, 1) / ($1 * 0.006 * log(0.02 / 0.012))) + ($2 * 3e-6 / 4.8e-5)); printf "%.4e mur=%s gaps=%s %.5e %.5e\n", (y / e) - 1, $1, $2, y, e}' |
	mbchk "mprism narrow gaps" 1e-2 4 || status=1
# (24) 窓の閉じた芯 (mwindow.peec) : 角形の環 (O) と窓 2 つ (EI) の ΔL。μr = 10 は体積積分方程式、1e6 は断面の Laplace 問題
for c in O EI; do
	for m in 0 10 1e6; do
		sed "s/^mprism = \(.*\) 1000\$/mprism = \1 $m/" "$SRC/mwindow.peec" > "$WORK/mb_a.peec"
		if [ $c = O ]; then
			# 窓の中を通って外を回る 1 巻き
			awk -v m=$m '/^(node|wire|mpath|end)/ {next} {print} END {
				n = split("-4 6 1.51 -4 6 -5 6 6 -5 6 6 8 -4 6 8 -4 6 1.49", x, " ");
				for (i = 1; i + 5 <= n; i += 3) printf "wire = %ge-3 %ge-3 %ge-3 %ge-3 %ge-3 %ge-3 1e-5 5.8e7 8\n", x[i], x[i+1], x[i+2], x[i+3], x[i+4], x[i+5];
				print "node = 1 -4e-3 6e-3 1.51e-3\nnode = 2 -4e-3 6e-3 1.49e-3";
				if (m > 0) print "mpath = line 0 0 12e-3 0 12e-3 12e-3 0 12e-3\nmpath = hole\nmpath = line 3e-3 3e-3 9e-3 3e-3 9e-3 9e-3 3e-3 9e-3"}' "$WORK/mb_a.peec" > "$WORK/mb_b.peec"
			awk '/^mprism/ {a = $0; next} /^mpath/ && (a != "") {print a; a = ""} {print} END {print "end"}' "$WORK/mb_b.peec" > "$WORK/mb_a.peec"
		fi
		if [ $m = 0 ]; then sed '/^mprism/d; /^mpath/d' "$WORK/mb_a.peec" > "$MR"; else cp "$WORK/mb_a.peec" "$MR"; fi
		mbz "$c mur=$m"
	done
done | awk 'BEGIN {PI = 4 * atan2(1, 1); g = 4e-7 * PI * 999999 * 3e-3; e[1] = 4.6858e-9; e[2] = g / 10.2340925; e[3] = 8.7446e-9; e[4] = g * 0.18930}
	{k = (NR - 1) % 3; if (k == 0) a = $4; else {n++; y = ($4 - a) / (2e6 * PI); printf "%.4e %s %s %.5e %.5e\n", (y / e[n]) - 1, $1, $2, y, e[n]}}' |
	mbchk "mprism closed cores" 6e-3 4 || status=1
# (25) 芯の中の B と損失 (corefield.peec の先頭コメント)
# cfp : core.csv の Σ loss dV を、磁性体を外したときの端子抵抗との差と比べる (物体は $1 個)
cfp() {
	run mb.peec
	cp "$csv" "$WORK/cf_1.csv"; cp "$WORK/core.csv" "$WORK/cf_core.csv"
	grep -Ev '^(mball|mrod|mprism|mpath|corefield)' "$MR" > "$WORK/cf_0.peec"
	run cf_0.peec
	awk -F, -v nb="$1" 'FNR == 1 {k++; next} k == 1 {r0 = $3} k == 2 {r1 = $3} k == 3 {p += $6 * $14; b[$2] = 1}
		END {n = 0; for (q in b) n++; printf "%.4e P=%.6e bodies=%d\n", (n == nb) ? ((p / ((r1 - r0) / 2)) - 1) : 1, p, n}' "$csv" "$WORK/cf_1.csv" "$WORK/cf_core.csv"
}
{
	cp "$SRC/corefield.peec" "$MR"
	cfp 1
	sed 's/^mprism = .*/& 0.1/; s/^end$/corefield = 2\nend/' "$SRC/mwindow.peec" > "$MR"
	cfp 1
	sed -e '/^planewave/d; /^nearfield/d; /^farfield/d' -e 's/^mball = .*/mball = 0.02 -0.01 0.03 0.01 5 10 0.3\nmrod = 0.02 -0.01 0.046 0.02 -0.01 0.052 0.012 0.006 2 16 2 200 0.1\ngroundplane = 0.015\ncorefield = 6/' "$SRC/mball_field.peec" > "$MR"
	cfp 2
	# 面導体 (リボン)・四辺形 (多角形)・層分割した面導体と、断面分割した角線 (体積セル) のそばの、μr = 3 の球 (導体の損失の変化が混ざらないように導電率は 1e12)
	for c in 'plate = 0 0 0  0.04 0 0  0 0.01 0  1e-4 1e12 8 2' 'quad = 0 0 0  0.04 0 0  0.04 0.01 0  0 0.01 0  1e-4 1e12 8 2' 'plate = 0 0 0  0.04 0 0  0 0.01 0  1e-3 1e12 8 2 2' 'bar = 0 0.005 0 0.04 0.005 0 0.01 1e-3 1e12 8 2 2'; do
		printf 'OpenPEEC 1 0\ntitle = ball near a strip\nnode = 1 0 0.005 0\nnode = 2 0.04 0.005 0\n%s\nmball = 0.021 0.006 0.007 0.005 5 3 0.5\ncorefield = 6\nport = 1 2 50\nfrequency = 1e6 1e6 0\nend\n' "$c" > "$MR"
		cfp 1
	done
} | mbchk "corefield loss vs port R" 1e-2 7 || status=1
{
	# 環状の芯 (帰路は 20 m 先) : 点ごとの B_φ (実部と虚部、符号も) と、1.5 倍・逆相の励振での損失 (2.25 倍)。μr = 3 は線の界の分が 1/3 を占める
	for m in '3 0.5' '1000 0.2'; do
		{ printf 'OpenPEEC 1 0\ntitle = toroid\n'; mbrect 0 20 20 1; printf "mrod = 0 0 -0.005 0 0 0.005 0.02 0.01 3 36 3 $m\ncorefield = 5\nexcitation = 1 1.5 180\nport = 1 2 50\nfrequency = 1e5 1e5 0\nend\n"; } > "$MR"
		run mb.peec
		awk -F, -v m="$m" 'BEGIN {split(m, u, " ")}
		NR > 1 {r = sqrt(($3 ^ 2) + ($4 ^ 2)); g = 2e-7 * u[1] * 1.5 / r; x = -$4 / r; y = $3 / r;
			d = sqrt((($7 + (g * x)) ^ 2) + (($9 + (g * y)) ^ 2) + ($11 ^ 2) + (($8 - (g * u[2] * x)) ^ 2) + (($10 - (g * u[2] * y)) ^ 2) + ($12 ^ 2)) / (g * sqrt(1 + (u[2] ^ 2)));
			if (!(d <= mx)) mx = d; p += $6 * $14; v += $6; n++}
		END {printf "%.4e toroid B (mur = %s, %d points)\n", (n == 500) ? mx : 1, m, n; pi = 4 * atan2(1, 1);
			printf "%.4e toroid P=%.5e\n", (p / (2 * pi * 1e5 * 4e-7 * pi * u[1] * u[2] * 2.25 * 0.01 * log(2) / (4 * pi))) - 1, p;
			printf "%.4e toroid volume\n", (v / (pi * 3e-4 * 0.01)) - 1}' "$WORK/core.csv"
	done
	# 半径 1 m のループの中心の球 (一様な界)
	printf 'OpenPEEC 1 0\ntitle = ball\nhelix = 0 0 0  0 0 1  1 0 0  0 0.9998  1e-4 5.8e7 60  1 2\nmball = 0 0 0 0.01 8 50\ncorefield = 5\nport = 1 2 50\nfrequency = 1e5 1e5 0\nend\n' > "$MR"
	run mb.peec
	awk -F, 'NR > 1 {m = 2e-7 * 4 * atan2(1, 1) * 150 / 52; d = sqrt(($7 ^ 2) + ($9 ^ 2) + (((($11 < 0) ? -$11 : $11) - m) ^ 2)) / m; if (!(d <= mx)) mx = d; n++}
		END {printf "%.4e ball (%d points)\n", (n == 250) ? mx : 1, n}' "$WORK/core.csv"
} | mbchk "corefield closed form" 5e-3 7 || status=1
# 既定では作らない、スレッド数によらない、不正な入力は拒否
cfbad=0
rm -f "$WORK/core.csv"
sed '/^corefield/d' "$SRC/corefield.peec" > "$MR"
run mb.peec
[ -e "$WORK/core.csv" ] && cfbad=1
sed 's/^corefield = .*/corefield = 1/' "$SRC/corefield.peec" > "$MR"
for n in 1 4; do
	(cd "$WORK" && "$PEEC" -n $n mb.peec > cf.out) || cfbad=1
	cp "$WORK/core.csv" "$WORK/cf_n$n.csv"
done
cmp -s "$WORK/cf_n1.csv" "$WORK/cf_n4.csv" || cfbad=1
for v in 's/^corefield = .*/corefield = 0/' 's/^corefield = .*/corefield = 65/' 's/^corefield = .*/corefield = x/' 's/^corefield = .*/corefield = 30/' '/^mp/d'; do
	sed "$v" "$SRC/corefield.peec" > "$MR"
	(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && cfbad=1
	grep -q 'corefield' "$WORK/cf.out" || cfbad=1
done
if [ "$cfbad" = 0 ]; then
	printf "%-24s -> OK (no file by default, -n 1 = -n 4, 5 invalid inputs rejected)\n" "corefield default/guard"
else
	printf "%-24s -> NG\n" "corefield default/guard" >&2
	status=1
fi
# (26) Steinmetz の式 (steinmetz = k alpha beta [物体番号]) : P = k f^α B^β、B は 1 周期の |B(t)| の最大値
{
	# 環状の芯 : B = μ0 |μ| I / (2πr) を体積で積分した閉形式。1.5 A、100 kHz、物体を指定した行は全体の行より優先
	{ printf 'OpenPEEC 1 0\ntitle = toroid\n'; mbrect 0 20 20 1; printf 'mrod = 0 0 -0.005 0 0 0.005 0.02 0.01 3 36 3 1000 0.2\ncorefield = 6\nexcitation = 1 1.5\nsteinmetz = 3.2 1.46 2.75 1\nsteinmetz = 100 1 2\nport = 1 2 50\nfrequency = 1e5 1e5 0\nend\n'; } > "$MR"
	run mb.peec
	cp "$log" "$WORK/st.log"
	awk -F, '{sub(/\r$/, "")} NR == 1 {ok = ($15 == "peakB[T]") && ($16 == "steinmetz[W/m^3]") && (NF == 16); next} {p += $6 * $16}
		END {pi = 4 * atan2(1, 1); b = 2.75; e = 3.2 * exp(1.46 * log(1e5)) * exp(b * log(2e-7 * 1000 * sqrt(1.04) * 1.5)) * 0.01 * 2 * pi * (exp((2 - b) * log(0.02)) - exp((2 - b) * log(0.01))) / (2 - b);
			printf "%.4e toroid P=%.6e %.6e\n", ok ? ((p / e) - 1) : 1, p, e}' "$WORK/core.csv"
	awk -F, 'FNR == 1 {k++; next} k == 1 {p += $6 * $16} END {print p}' "$WORK/core.csv" > "$WORK/st_p.txt"
	grep -A2 '^=== flux density' "$WORK/st.log" | tail -1 | awk -v p="$(cat "$WORK/st_p.txt")" '{printf "%.4e log total\n", ($8 / p) - 1}'
	# 直交する 2 つのループの中心の球 (B は一様)。電流の比と位相で、直線・楕円・円の偏波になる。係数の無い物体は 0。resistor は 2 つの回路の電位の基準をつなぐだけ
	for c in '1 0' '1 90' '0.5 90' '0.7 35'; do
		{ printf 'OpenPEEC 1 0\ntitle = ball in two loops\nhelix = 0 0 0  0 0 1  1 0 0  0 0.9998  1e-4 5.8e7 60  1 2\nhelix = 0 0 0  1 0 0  0 0 1.1  0 0.9998  1e-4 5.8e7 60  3 4\nresistor = 1 3 1e3\nmball = 0 0 0 0.01 5 50\nmball = 0.3 0.3 0.3 0.01 2 50\ncorefield = 4\nport = 1 2 50\nport = 3 4 50\n'
			printf 'excitation = 1 1 0\nexcitation = 2 %s %s\nsteinmetz = 7 1.3 2.4 1\nfrequency = 2e5 2e5 0\nend\n' $c; } > "$MR"
		run mb.peec
		awk -F, -v c="$c" 'BEGIN {split(c, u, " "); pi = 4 * atan2(1, 1); g = 2e-7 * pi * 150 / 52; a = u[1] / 1.1;
			for (i = 0; i < 36000; i++) {t = i * pi / 18000; x = cos(t); y = a * cos(t + (u[2] * pi / 180)); s = (x * x) + (y * y); if (s > m) m = s}
			m = g * sqrt(m); e = 7 * exp(1.3 * log(2e5)) * exp(2.4 * log(m))}
			NR > 1 && $2 == 1 {d = ($15 / m) - 1; if (d < 0) d = -d; if (!(d <= mx)) mx = d; d = (($16 / e) - 1) / 2.4; if (d < 0) d = -d; if (!(d <= mx)) mx = d; n++}
			NR > 1 && $2 == 2 && (($16 + 0) != 0) {mx = 1}
			END {printf "%.4e ball (%s) n=%d\n", (n == 128) ? mx : 1, c, n}' "$WORK/core.csv"
	done
} | mbchk "corefield Steinmetz" 5e-3 6 || status=1
stbad=0
sed 's/^corefield = .*/corefield = 2/' "$SRC/corefield.peec" > "$MR"
run mb.peec
tr -d '\r' < "$WORK/core.csv" > "$WORK/st_0.csv"     # Windows の CSV は CRLF : 後ろの列を切ると \r も消えるので、両方から除いて比べる
sed 's/^corefield = .*/&\nsteinmetz = 1 1.5 2.5/' "$MR" > "$WORK/st_a.peec"
run st_a.peec
tr -d '\r' < "$WORK/core.csv" | cut -d, -f1-14 | cmp -s - "$WORK/st_0.csv" || stbad=1
for v in '1 1.5' '0 1.5 2.5' '1 -1 2.5' '1 1.5 0' '1 1.5 x' '1 1.5 2.5 0' '1 1.5 2.5 2' '1 1.5 2.5 1 1' '1 1.5 2.5\nsteinmetz = 2 1.5 2.5' nocf; do
	if [ "$v" = nocf ]; then sed 's/^corefield = .*/steinmetz = 1 1.5 2.5/' "$SRC/corefield.peec" > "$MR"; else sed "s/^corefield = .*/&\nsteinmetz = $v/" "$SRC/corefield.peec" > "$MR"; fi
	(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && stbad=1
	grep -q 'steinmetz' "$WORK/cf.out" || stbad=1
done
if [ "$stbad" = 0 ]; then
	printf "%-24s -> OK (other columns unchanged, 10 invalid inputs rejected)\n" "corefield Steinmetz guard"
else
	printf "%-24s -> NG\n" "corefield Steinmetz guard" >&2
	status=1
fi
# (27) 正弦波でない電流の損失 (corewave、iGSE) : P = (1/T) ∫ ki |dB/dt|^α (ΔB)^(β-α) dt
# 環状の芯の B = μ0 |μ| i / (2πr) を体積で積分した閉形式。cwt : corewave などの行 (1 行 1 引数) を足して実行
cwt() {
	{ printf 'OpenPEEC 1 0\ntitle = toroid\n'; mbrect 0 20 20 1; mbrect 0.0012 25 20 3 2; printf 'resistor = 1 3 1e3\nmrod = 0 0 -0.005 0 0 0.005 0.02 0.01 2 24 2 1000 0.2\ncorefield = 7\nsteinmetz = 3.2 1.46 2.75\nport = 1 2 50\nport = 4 3 50\nfrequency = 1e5 1e5 0\n'; printf '%s\n' "$@"; echo end; } > "$MR"
	run mb.peec
}
# cwp <名前> <区間の列 "割合 時間 振れ ΔB" を並べたもの> : Σ 割合 dt (|di|/dt)^α ΔB^(β-α) との比
cwp() {
	awk -F, -v lb="$1" -v s="$2" '{sub(/\r$/, "")} NR == 1 {ok = ($17 == "Bpp[T]") && ($18 == "igse[W/m^3]") && (NF == 18); next} {p += $6 * $18}
		END {pi = 4 * atan2(1, 1); a = 1.46; b = 2.75; n = 20000; for (k = 0; k < n; k++) c += exp(a * log(cos((k + 0.5) * pi / (2 * n)))); c *= 2 * pi / n;
			ki = 3.2 / (exp((a - 1) * log(2 * pi)) * exp((b - a) * log(2)) * c); m = split(s, x, " ");
			for (k = 1; k < m; k += 4) e += x[k] * x[k+1] * exp(a * log(1e5 * x[k+2] / x[k+1])) * exp((b - a) * log(x[k+3]));
			e *= ki * exp(b * log(2e-7 * 1000 * sqrt(1.04))) * 0.01 * 2 * pi * (exp((2 - b) * log(0.02)) - exp((2 - b) * log(0.01))) / (2 - b);
			printf "%.4e %s P=%.6e %.6e\n", ok ? ((p / e) - 1) : 1, lb, p, e}' "$WORK/core.csv"
}
{
	# 三角波 (デューティ 0.2、直流 5 A を重ねる)
	cwt 'corewave = 1 0.1 5 0.3 8'
	cwp 'triangle D=0.2' '1 0.2 3 3 1 0.8 3 3'
	cp "$log" "$WORK/ig.log"
	awk -F, 'NR > 1 {p += $6 * $18} END {print p}' "$WORK/core.csv" > "$WORK/ig_p.txt"
	grep -A2 '^=== flux density' "$WORK/ig.log" | tail -1 | awk -v p="$(cat "$WORK/ig_p.txt")" '{printf "%.4e log total\n", ($9 / p) - 1}'
	# 入れ子のマイナーループ (振れ幅 10 の中に 4 と 2、4 の中に 1)。符号を反転した波形、2 つの巻線に分けた波形でも同じ
	mlp='1 0.2 6 10  0.5 0.2 8 10  1 0.15 5 10  0.714285714285714 0.2 7 10  1 0.05 3 4  0.5 0.1 2 4  0.5 0.2 8 4  1 0.05 1 1  0.5 0.1 2 1  1 0.05 2 2  0.285714285714286 0.2 7 2'
	cwt 'corewave = 1 0 0 0.2 6 0.25 3 0.3 4 0.4 2 0.6 10 0.75 5 0.8 7'
	cwp 'minor loops' "$mlp"
	cwt 'corewave = 1 0 1 0.2 -5 0.25 -2 0.3 -3 0.4 -1 0.6 -9 0.75 -4 0.8 -6'
	cwp 'inverted' "$mlp"
	# (2 つ目は逆向きのポートに符号を反転して流し、時刻は 0.3 ずらす)
	cwt 'corewave = 1 0.3 0 0.9 10' "$(awk 'BEGIN {n = split("0.75 5 0.8 7 0 0 0.2 6 0.25 3 0.3 4 0.4 2 0.6 10", x, " "); printf "corewave = 2"; for (k = 1; k < n; k += 2) printf " %.10g %.12g", x[k] + ((x[k] > 0.7) ? -0.7 : 0.3), ((x[k] < 0.6) ? (x[k] / 0.06) : ((1 - x[k]) * 25)) - x[k+1]}')"
	cwp 'two windings' "$mlp"
	# 正弦波を 48 点の折れ線にすると、steinmetz の値に戻る
	cwt 'excitation = 1 1.5' "$(awk 'BEGIN {printf "corewave = 1"; for (k = 0; k < 48; k++) printf " %.10g %.10g", k / 48, 1.5 * cos(k * atan2(1, 1) / 6)}')"
	awk -F, 'NR > 1 {a += $6 * $16; b += $6 * $18} END {printf "%.4e sine %.6e %.6e\n", (b / a) - 1, b, a}' "$WORK/core.csv"
	# 直交する 2 つのループの中の球を、円を描く磁界 (48 角形) で回す : |dB/dt| は弦、ΔB は直径。係数の無い物体は 0
	{ printf 'OpenPEEC 1 0\ntitle = ball in two loops\nhelix = 0 0 0  0 0 1  1 0 0  0 0.9998  1e-4 5.8e7 60  1 2\nhelix = 0 0 0  1 0 0  0 0 1.1  0 0.9998  1e-4 5.8e7 60  3 4\nresistor = 1 3 1e3\nmball = 0 0 0 0.01 5 50\nmball = 0.3 0.3 0.3 0.01 2 50\ncorefield = 4\nport = 1 2 50\nport = 3 4 50\nsteinmetz = 7 1.3 2.4 1\nfrequency = 2e5 2e5 0\n'
		awk 'BEGIN {for (p = 1; p <= 2; p++) {printf "corewave = %d", p; for (k = 0; k < 48; k++) {q = k * atan2(1, 1) / 6; printf " %.10g %.10g", k / 48, (p == 1) ? cos(q) : (1.1 * sin(q))} print ""} print "end"}'; } > "$MR"
	run mb.peec
	awk -F, 'BEGIN {pi = 4 * atan2(1, 1); a = 1.3; b = 2.4; g = 2e-7 * pi * 150 / 52; n = 20000; for (k = 0; k < n; k++) c += exp(a * log(cos((k + 0.5) * pi / (2 * n)))); c *= 2 * pi / n;
			e = 7 / (exp((a - 1) * log(2 * pi)) * exp((b - a) * log(2)) * c) * exp(a * log(2e5 * 48 * 2 * g * sin(pi / 48))) * exp((b - a) * log(2 * g))}
		NR > 1 && $2 == 1 {d = ($17 / (2 * g)) - 1; if (d < 0) d = -d; if (!(d <= mx)) mx = d; d = (($18 / e) - 1) / b; if (d < 0) d = -d; if (!(d <= mx)) mx = d; n1++}
		NR > 1 && $2 == 2 && (($18 + 0) != 0) {mx = 1}
		END {printf "%.4e rotating n=%d\n", (n1 == 128) ? mx : 1, n1}' "$WORK/core.csv"
} | mbchk "corefield iGSE" 5e-3 7 || status=1
igbad=0
sed 's/^corefield = .*/corefield = 2\nsteinmetz = 1 1.5 2.5/' "$SRC/corefield.peec" > "$MR"
run mb.peec
tr -d '\r' < "$WORK/core.csv" > "$WORK/ig_0.csv"
sed 's/^steinmetz = .*/&\ncorewave = 1 0 0 0.3 1/' "$MR" > "$WORK/ig_a.peec"
for n in 1 4; do
	(cd "$WORK" && "$PEEC" -n $n ig_a.peec > cf.out) || igbad=1
	cp "$WORK/core.csv" "$WORK/ig_n$n.csv"
done
cmp -s "$WORK/ig_n1.csv" "$WORK/ig_n4.csv" || igbad=1
tr -d '\r' < "$WORK/core.csv" | cut -d, -f1-16 | cmp -s - "$WORK/ig_0.csv" || igbad=1
for v in '1 0 0' '1 0 0 0.3' '1 0 0 1 1' '1 0 0 0 1' '1 0.5 0 0.3 1' '1 -0.1 0 0.3 1' '1 0 0 0.3 x' '0 0 0 0.3 1' '2 0 0 0.3 1' '1 0 0 0.3 1\ncorewave = 1 0 0 0.3 1' nost; do
	if [ "$v" = nost ]; then sed 's/^corefield = .*/&\ncorewave = 1 0 0 0.3 1/' "$SRC/corefield.peec" > "$MR"; else sed "s/^corefield = .*/&\nsteinmetz = 1 1.5 2.5\ncorewave = $v/" "$SRC/corefield.peec" > "$MR"; fi
	(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && igbad=1
	grep -q 'corewave' "$WORK/cf.out" || igbad=1
done
if [ "$igbad" = 0 ]; then
	printf "%-24s -> OK (other columns unchanged, -n 1 = -n 4, 11 invalid inputs rejected)\n" "corefield iGSE guard"
else
	printf "%-24s -> NG\n" "corefield iGSE guard" >&2
	status=1
fi
# (28) 直流重畳 (dcbias) と飽和 (bsat = Froehlich-Kennelly、bhcurve = 表)。bzl : 磁性体の有無の差の Z と、ログの動作点の表 (物体ごとに H B μ_sec μ_inc) を 1 行で出す
bzl() {
	run mb.peec
	cp "$csv" "$WORK/sa_1.csv"
	grep -A"$(( $1 + 1 ))" '^=== DC bias' "$log" | tail -"$1" | tr -d '\r' | awk '{printf "%s %s %s %s ", $2, $3, $5, $6}' > "$WORK/sa_t.txt"
	grep -Ev '^(mball|mrod|mprism|mpath|dcbias|bsat|bhcurve)' "$MR" > "$WORK/sa_0.peec"
	run sa_0.peec
	awk -F, 'FNR == 1 {k++; next} k == 1 {r0 = $3; x0 = $4} k == 2 {printf "%.12e %.12e ", $3 - r0, $4 - x0}' "$csv" "$WORK/sa_1.csv"
	cat "$WORK/sa_t.txt"
	echo
}
{
	# 環状の芯 2 個 (同じ軸の線、材料と Bs が別、損失つき) : |H|² の平均 = I² ln(b/a)/(2π² (b² - a²))、ΔL = μ0 Σ (μ_inc - 1) h ln(b/a)/2π、
	# 損失は (μ_inc - 1)/(μr - 1) 倍。40 A。物体を指定した bsat が優先。2 つ目の回路の直流は芯を 1 回ずつ往復するので効かない
	for i in 40 -400 0; do
		{ printf 'OpenPEEC 1 0\ntitle = toroids\n'; mbrect 0 20 20 1; printf "mrod = 0 0 -0.005 0 0 0.005 0.02 0.01 2 24 2 1000 0.2\nmrod = 0 0 0.02 0 0 0.03 0.02 0.01 2 24 2 3000 0.01\nbsat = 0.4\nbsat = 0.7 2\ndcbias = 1 $i\nport = 1 2 50\nfrequency = 1e5 1e5 0\nend\n"; } > "$MR"
		bzl 2 | awk -v i="$i" 'function ab(x) {return (x < 0) ? -x : x}
			{pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; h = ab(i) * sqrt(log(2) / (2 * pi * pi * 3e-4)); g = m0 * 0.01 * log(2) / (2 * pi) * 2e5 * pi;
			x1 = 999 * m0 * h / 0.4; x2 = 2999 * m0 * h / 0.7; k1 = 1 / ((1 + x1) ^ 2); k2 = 1 / ((1 + x2) ^ 2);
			e = ab(($2 / (g * ((999 * k1) + (2999 * k2)))) - 1); d = ab(($1 / (g * ((200 * k1) + (30 * k2)))) - 1); if (d > e) e = d;
			if (h > 0) {d = ab(($3 / h) - 1); if (d > e) e = d; b = (m0 * h) + (0.7 * x2 / (1 + x2)); d = ab(($8 / b) - 1); if (d > e) e = d; d = ab(($9 / (b / (m0 * h))) - 1); if (d > e) e = d}
			d = ab(($10 / (1 + (2999 * k2))) - 1); if (d > e) e = d; printf "%.4e toroids I=%s\n", (NF == 10) ? e : 1, i}'
	done
	# 表の途中の直線の区間 (J の傾きが 3 区間同じ) : J と dJ/dH は直線そのもの。μr (表の初めの傾き) に対する比で縮む
	{ printf 'OpenPEEC 1 0\ntitle = toroid\n'; mbrect 0 20 20 1; printf 'mrod = 0 0 -0.005 0 0 0.005 0.02 0.01 2 24 2 1592.5494 0.05\n'
		awk 'BEGIN {pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; n = split("50 0.1 100 0.2 200 0.25 300 0.3 400 0.35 500 0.4 2000 0.45", x, " "); printf "bhcurve = 1"; for (k = 1; k < n; k += 2) printf " %s %.12g", x[k], x[k+1] + (m0 * x[k]); printf "\ndcbias = 1 %.12g\n", 350 / sqrt(log(2) / (2 * pi * pi * 3e-4))}'
		printf 'port = 1 2 50\nfrequency = 1e5 1e5 0\nend\n'; } > "$MR"
	bzl 1 | awk 'function ab(x) {return (x < 0) ? -x : x} {pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; k = 5e-4 / 2e-3; g = m0 * 0.01 * log(2) / (2 * pi) * 2e5 * pi;
		e = ab(($2 / (g * 1591.5494 * k)) - 1); d = ab(($1 / (g * 79.62747 * k)) - 1); if (d > e) e = d; d = ab(($4 / (0.325 + (m0 * 350))) - 1); if (d > e) e = d; printf "%.4e table\n", (NF == 6) ? e : 1}'
	# 一様な界 (半径 1 m、60 角形のループの中心) の中の球 : 中の H は一様で、H + J(H)/(3 μ0) = H0
	for i in 1e4 3e5; do
		printf "OpenPEEC 1 0\ntitle = ball\nhelix = 0 0 0  0 0 1  1 0 0  0 0.9998  1e-4 5.8e7 60  1 2\nmball = 0 0 0 0.01 5 50\nbsat = 0.4\ndcbias = 1 $i\nport = 1 2 50\nfrequency = 1e5 1e5 0\nend\n" > "$MR"
		bzl 1 | awk -v i="$i" '{pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; q = i * 0.5 * 60 / pi * sin(pi / 60) / cos(pi / 60); lo = 0; hi = q;
			for (k = 0; k < 200; k++) {h = (lo + hi) / 2; x = 49 * m0 * h / 0.4; if (h + (0.4 * x / (1 + x) / (3 * m0)) > q) hi = h; else lo = h}
			printf "%.4e ball I=%s H=%.6e %.6e\n", ($3 / h) - 1, i, $3, h}'
	done
	# 空隙 (3 μm) のある薄い環 (半径 18 〜 20 mm) : H l + B g/μ0 = I の H (l = 2π × 対数平均の半径)。ΔL は、μr = μ_inc の線形の芯を直接解いた値
	for i in 20 200; do
		sed "s/^dcbias = .*/dcbias = 1 $i/" "$SRC/dcbias.peec" > "$MR"
		bzl 1 | awk -v i="$i" '{pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; g = 3e-6; w = 0.006 * log(20 / 18) / (2 * pi); s = 0.006 * 0.002; l = s / w; lo = 0; hi = i / l;
			for (k = 0; k < 200; k++) {h = (lo + hi) / 2; x = 9999 * m0 * h / 0.45; if ((h * (l + g)) + (0.45 * x / (1 + x) * g / m0) > i) hi = h; else lo = h}
			printf "%.4e gapped ring I=%s H=%.4e %.4e\n", ($3 / h) - 1, i, $3, h}'
		cp "$WORK/sa_1.csv" "$WORK/sa_2.csv"
		sed -e '/^dcbias/d; /^bsat/d' -e "s/0.006 0.003 1e4\$/0.006 0.003 $(awk '{print $4}' "$WORK/sa_t.txt")/" "$WORK/mb.peec" > "$WORK/sa_l.peec"
		run sa_l.peec
		awk -F, 'FNR == 2 {x[++n] = $4} END {printf "%.4e gapped ring, linear core\n", ((x[1] / x[2]) - 1) * 100}' "$csv" "$WORK/sa_2.csv"
	done
} | mbchk "dcbias closed form" 1e-2 10 || status=1
# 相互に結合した物体 (I 形で閉じた E 形、10 μm の隙間、μr = 1e5 と曲線が別) でも収束し、直流 0 の極限は線形と一致。spice = 1 の L も縮めた値、不正な入力は拒否
sabad=0
bi='mprism = 1.001e-2 0 0  1 0 0  0 1 0  3e-3 2e-3  15915.4943\nmpath = line 0 0  3e-3 0  3e-3 16e-3  0 16e-3'
sed -e "s/^corefield = .*/$bi/" -e 's/1000 0.1$/1e5/' "$SRC/corefield.peec" > "$WORK/sa_e.peec"
for i in 1e-9 3 100; do
	sed "s/^port = .*/&\nbsat = 0.3\nbhcurve = 2 5 0.1 10 0.2 30 0.4 100 0.5 1000 0.6\ndcbias = 1 $i/" "$WORK/sa_e.peec" > "$MR"
	run mb.peec
	tail -1 "$csv" | awk -F, '{printf "%s ", $4}'
done > "$WORK/sa_x.txt"
cp "$csv" "$WORK/sa_n.csv"
(cd "$WORK" && "$PEEC" -n 4 mb.peec > /dev/null) || sabad=1
cmp -s "$csv" "$WORK/sa_n.csv" || sabad=1
cp "$WORK/sa_e.peec" "$MR"
run mb.peec
tail -1 "$csv" | awk -F, -v s="$(cat "$WORK/sa_x.txt")" '{split(s, x, " "); d = (x[1] / $4) - 1; if (d < 0) d = -d; exit ((d < 1e-6) && (x[2] < x[1]) && (x[3] < 0.5 * x[2]) && (x[3] > 0)) ? 0 : 1}' || sabad=1
{ printf 'OpenPEEC 1 0\ntitle = toroid\nspice = 1\n'; mbrect 0 20 20 1; printf 'mrod = 0 0 -0.005 0 0 0.005 0.02 0.01 2 24 2 1000\nbsat = 0.4\ndcbias = 1 40\nport = 1 2 50\nfrequency = 1e5 1e5 0\nend\n'; } > "$WORK/sa_sp.peec"
spexp "dcbias spice reimport" "$WORK/sa_sp.peec"
for v in 'dcbias = 1 1' 'bsat = 0.4' 'dcbias = 2 1\nbsat = 0.4' 'dcbias = 1 x\nbsat = 0.4' 'dcbias = 1 1\ndcbias = 1 2\nbsat = 0.4' 'dcbias = 1 1\nbsat = 0' 'dcbias = 1 1\nbsat = 0.4 2' 'dcbias = 1 1\nbsat = 0.4 1\nbsat = 0.3 1' 'dcbias = 1 1\nbhcurve = 1 100 0.2' 'dcbias = 1 1\nbhcurve = 1 100 0.2 50 0.3' 'dcbias = 1 1\nbhcurve = 1 100 0.2 200 0.2'; do
	sed "s/^corefield = .*/$v/" "$SRC/corefield.peec" > "$MR"
	(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && sabad=1
	grep -Eq 'dcbias|bsat|bhcurve' "$WORK/cf.out" || sabad=1
done
# 直流の通り道が無いポート
printf 'OpenPEEC 1 0\ntitle = open\nnode = 1 0 0 0\nnode = 2 0.1 0 0\nwire = 0 0 0 0.1 0 0 1e-4 5.8e7 2\ncapacitor = 2 3 1e-9\nresistor = 3 0 1\nresistor = 1 4 1\ncapacitor = 4 0 1e-9\nport = 1 3 50\nport = 1 2 50\nmball = 0.05 0.02 0 0.01 2 50\nbsat = 0.4\ndcbias = 1 1\nfrequency = 1e5 1e5 0\nend\n' > "$MR"
(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && sabad=1
grep -q 'no DC path' "$WORK/cf.out" || sabad=1
if [ "$sabad" = 0 ]; then
	printf "%-24s -> OK (coupled bodies, -n 1 = -n 4, 12 invalid inputs rejected)\n" "dcbias coupled/guard"
else
	printf "%-24s -> NG\n" "dcbias coupled/guard" >&2
	status=1
fi
# (29) 場所ごとの飽和 (satcells)。scz : 芯の有無の差の Z を 1 行で出し、芯のある側の結果を sc_1.csv / sat.csv / $log に残す
scz() {
	grep -Ev '^(mrod|mprism|mpath|dcbias|bsat|bhcurve|satcells|corefield)' "$MR" > "$WORK/sc_0.peec"
	run sc_0.peec
	cp "$csv" "$WORK/sc_0.csv"
	run mb.peec
	cp "$csv" "$WORK/sc_1.csv"
	awk -F, 'FNR == 1 {k++; next} k == 1 {r0 = $3; x0 = $4} k == 2 {printf "%.12e %.12e\n", $3 - r0, $4 - x0}' "$WORK/sc_0.csv" "$WORK/sc_1.csv"
}
{
	# 環状の芯 (外径は内径の 3 倍。飽和は内側から進む) と、離れた線形の芯 (曲線の無い物体)
	for i in 40 -400; do
		{ printf 'OpenPEEC 1 0\ntitle = toroids\n'; mbrect 0 60 60 1; printf "mrod = 0 0 -0.005 0 0 0.005 0.03 0.01 2 24 4 2000 0.05\nmrod = 0 0 0.02 0 0 0.03 0.03 0.02 2 24 1 51\nbsat = 0.4 1\ndcbias = 1 $i\nsatcells = 1\nport = 1 2 50\nfrequency = 1e5 1e5 0\nend\n"; } > "$MR"
		scz | awk -v i="$i" 'function ab(x) {return (x < 0) ? -x : x}
			{pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; n = 2000; s = 0;
			for (k = 0; k < n; k++) {r = 0.01 + (0.02 * (k + 0.5) / n); s += 0.02 / n / r / ((1 + (1999 * m0 * ab(i) / (2 * pi * r * 0.4))) ^ 2)}
			w = m0 * 0.01 * 1e5; printf "%.4e toroid dL I=%s\n%.4e toroid dR I=%s\n", ($2 / (w * ((1999 * s) + (50 * log(1.5))))) - 1, i, ($1 / (w * 100 * s)) - 1, i}'
		# sat.csv : ∫|H|² dV = I² h ln 3 / 2π、B は軸のまわりの向き (右ねじ)
		tr -d '\r' < "$WORK/sat.csv" | awk -F, -v i="$i" '$1 == 1 {b = ((($7 * $2) - ($6 * $3)) / sqrt(($2 ^ 2) + ($3 ^ 2))) * ((i < 0) ? -1 : 1); if (b < 0.98 * $10) bad = 1; s += $5 * ($9 ^ 2); n++}
			END {printf "%.4e toroid sat.csv I=%s\n", (!bad && (n == 192)) ? (s / (i * i * 0.01 * log(3) / (8 * atan2(1, 1)))) - 1 : 1, i}'
	done
	# 開いた棒 : 直流 0 の極限は、表面を分ける線形の解と同じ。曲線の初めの傾きが μr と少し違っても、交流の μr は物体の値
	printf 'OpenPEEC 1 0\ntitle = rod\nhelix = 0 0 0  0 0 1  0.03 0 0  0 0.9998  1e-4 5.8e7 24  1 2\nmrod = 0 0 -0.03 0 0 0.03 0.01 0 6 12 2 200\nport = 1 2 50\nfrequency = 1e5 1e5 0\nend\n' > "$MR"
	scz > "$WORK/sc_r.txt"
	sed 's/^port/satcells = 4\ndcbias = 1 1e-6\nbhcurve = 1 100 0.02513 400 0.08 1000 0.2\nport/' "$MR" > "$WORK/sc_t.peec"
	mv "$WORK/sc_t.peec" "$MR"
	scz | cat "$WORK/sc_r.txt" - | awk '{x[NR] = $2} END {printf "%.4e rod, small current\n", (x[2] / x[1]) - 1}'
} | mbchk "satcells closed form" 2e-2 7 || status=1
# E 形の芯 : 独立実装 (tools/vie_core.py sat) の ΔL と、|H| と |B| の実効値
for v in '300 3.9787e-9 9.0314e3 0.22770' '1000 8.5229e-10 4.6744e4 0.34695'; do
	sed "s/^dcbias = .*/dcbias = 1 ${v%% *}/" "$SRC/satcells.peec" > "$MR"
	echo "$(scz) $(grep -A2 '^=== DC bias' "$log" | tail -1 | tr -d '\r') $v"
done | awk '{printf "%.4e E core dL I=%s\n%.4e E core rms H (half of the relative error)\n%.4e E core rms B\n", ($2 / (8e6 * atan2(1, 1) * $11)) - 1, $10, 0.5 * (($4 / $12) - 1), ($5 / $13) - 1}' | mbchk "satcells vs vie_core" 2e-2 6 || status=1
# 損失の合計 = 端子抵抗の増分 (物体 2 個、材料が別、地板の鏡像)。鏡像を実物で置いた解とも一致 (直流も鏡像の向き)
sc2='mprism = 1.05e-2 0 0  1 0 0  0 1 0  3e-3 3e-3  2000 0.02\nmpath = line 0 0  3e-3 0  3e-3 16e-3  0 16e-3'
sed "s/1.5e-3  100\$/3e-3  1000 0.1/; s/^bsat.*/$sc2\nbsat = 0.4 1\nbhcurve = 2 40 0.1 100 0.2 300 0.3 1000 0.4/; s/^dcbias = .*/dcbias = 1 60\ncorefield = 1/; s/^satcells = .*/satcells = 1/" "$SRC/satcells.peec" > "$WORK/sc_e.peec"
sed 's/^port/groundplane = z -2.5e-3\nport/' "$WORK/sc_e.peec" > "$MR"
{
	scz > "$WORK/sc_g.txt"
	tr -d '\r' < "$WORK/core.csv" | awk -F, -v z="$(cat "$WORK/sc_g.txt")" 'NR > 1 {s += 2 * $6 * $14; m[$2] += $6 * $14} END {split(z, a, " "); printf "%.4e loss = port R\n", ((m[1] > 0) && (m[2] > 0)) ? (s / a[1]) - 1 : 1}'
	awk 'function mir(z) {return sprintf("%.12g", -5e-3 - z)}
		/^end/ {next}
		/^(node|wire|mprism|mpath)/ {l = $0; keep[++n] = l}
		/^node/ {$3 += 2; $6 = mir($6); print l; print; next}
		/^wire/ {$5 = mir($5); $8 = mir($8); print l; print; next}
		/^mprism/ {$5 = -5e-3 - $5 - 3e-3; mp[++k] = $0; print l; next}
		/^mpath/ {if (l != "") mp[++k] = $0; print; next}
		/^port/ {for (i = 1; i <= k; i++) print mp[i]; print "resistor = 1 3 1e6\n" $0 "\nport = 3 4 50"; next}
		/^dcbias/ {print; print "dcbias = 2 -60"; next}
		/^bsat/ {print; print "bsat = 0.4 3"; next}
		/^bhcurve/ {print; $3 = 4; print; next}
		/^corefield/ {next} {print} END {print "end"}' "$WORK/sc_e.peec" > "$MR"
	run mb.peec
	awk '/^Z11/ {i = 1} /^Z12/ {i = 2} /^[ZS]2/ {i = 0} (i > 0) && (NF >= 3) && ($1 ~ /^[0-9]/) {x[i] = $3 + 0; r[i] = $2 + 0} END {printf "%.12e %.12e\n", r[1] - r[2], x[1] - x[2]}' "$log" > "$WORK/sc_a.txt"
	grep -Ev '^(mprism|mpath|dcbias|bsat|bhcurve|satcells)' "$MR" > "$WORK/sc_0.peec"
	run sc_0.peec
	awk '/^Z11/ {i = 1} /^Z12/ {i = 2} /^[ZS]2/ {i = 0} (i > 0) && (NF >= 3) && ($1 ~ /^[0-9]/) {x[i] = $3 + 0; r[i] = $2 + 0} END {printf "%.12e %.12e\n", r[1] - r[2], x[1] - x[2]}' "$log" |
		cat "$WORK/sc_g.txt" "$WORK/sc_a.txt" - | awk '{r[NR] = $1; x[NR] = $2} END {printf "%.4e image X\n%.4e image R (0.01 of the relative error)\n", ((x[2] - x[3]) / x[1]) - 1, 0.01 * (((r[2] - r[3]) / r[1]) - 1)}'
} | mbchk "satcells energy/image" 1e-4 3 || status=1
# SPICE、スレッド数、不正な入力
sed 's/^title/spice = 1\ntitle/; s/1.5e-3  100$/3e-3  100/; s/^satcells = .*/satcells = 1/' "$SRC/satcells.peec" > "$WORK/sc_sp.peec"
spexp "satcells spice reimport" "$WORK/sc_sp.peec"
scbad=0
cp "$WORK/sc_e.peec" "$MR"
for n in 1 4; do
	(cd "$WORK" && "$PEEC" -n $n mb.peec > /dev/null) || scbad=1
	for f in zin sat core; do cp "$WORK/$f.csv" "$WORK/sc_$f$n.csv"; done
done
for f in zin sat core; do cmp -s "$WORK/sc_${f}1.csv" "$WORK/sc_${f}4.csv" || scbad=1; done
for v in 's/^satcells = .*/satcells = 0/' 's/^satcells = .*/satcells = 65/' 's/^satcells = .*/satcells = 2 2/' '/^dcbias/d; /^bsat/d; /^bhcurve/d' 's/^corefield.*/mball = 0.1 0 0 0.01 2 100/' 's/^satcells = .*/satcells = 64/'; do
	sed "$v" "$WORK/sc_e.peec" > "$MR"
	(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && scbad=1
	grep -q 'satcells' "$WORK/cf.out" || scbad=1
done
if [ "$scbad" = 0 ]; then
	printf "%-24s -> OK (-n 1 = -n 4, 6 invalid inputs rejected)\n" "satcells threads/guard"
else
	printf "%-24s -> NG\n" "satcells threads/guard" >&2
	status=1
fi
# (30) L-I 曲線 (dcsweep) : 環状の芯の L(I)・|H|・|B| と、L が決まった割合だけ下がる電流
grep -Ev '^(mrod|bsat|dcbias|dcsweep)' "$SRC/dcsweep.peec" > "$MR"
run mb.peec
l0=$(tail -1 "$csv" | tr -d '\r' | awk -F, '{printf "%.12e", $4 / (8e5 * atan2(1, 1))}')
sed '/^dcsweep/d' "$SRC/dcsweep.peec" > "$MR"
run mb.peec
cp "$csv" "$WORK/dw_z.csv"
cp "$SRC/dcsweep.peec" "$MR"
run mb.peec
dwbad=0
cmp -s "$csv" "$WORK/dw_z.csv" || dwbad=1
{ tr -d '\r' < "$WORK/li.csv" | sed '1d; s/,/ /g; s/^/p /'; tr -d '\r' < "$log" | awk '/^L = L0/ {print "d", $5, $10}'; } | awk -v l0="$l0" 'function ab(x) {return (x < 0) ? -x : x}
	BEGIN {pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; g = m0 * 999 * 0.01 * log(2) / (2 * pi); c = sqrt(log(2) / (2 * pi * pi * 3e-4))}
	$1 == "p" {n++; h = ab($2) * c; x = 999 * m0 * h / 0.4; e = ab($3 - l0 - (g / ((1 + x) ^ 2))) / (g + l0); if (!(e <= el)) el = e;
		if (h > 0) {e = ab(($5 / h) - 1); if (!(e <= eh)) eh = e; e = ab(($6 / ((m0 * h) + (0.4 * x / (1 + x)))) - 1); if (!(e <= eb)) eb = e}
		e = ab($2 - (-40 + (2 * (n - 1)))); if (!(e <= ei)) ei = e}
	$1 == "d" {q = $2 / 100; x = (1 / sqrt(1 - (q * (g + l0) / g))) - 1; i = x * 0.4 / (999 * m0 * c); printf "%.4e L0 - %s %%\n", (ab($3) / i) - 1, $2; if ($3 < 0) neg++}
	END {printf "%.4e L(I) / L(0)\n%.4e absH\n%.4e absB (10 times the relative error)\n%.4e currents, negative side\n", el, eh, 10 * eb, ((n == 121) && (neg == 4)) ? ei : 1}' | mbchk "dcsweep toroid" 2e-2 12 || status=1
# 直流の磁束鎖交数 λ = (L 芯なし + g/(1 + x)) I、割線の L = λ/I、磁気エネルギー ∫I dλ の閉形式 (大きさの目安は芯が線形のときの値)
tr -d '\r' < "$WORK/li.csv" | awk -F, -v l0="$l0" 'NR == 1 {ok = ($6 == "flux[Wb]") && ($7 == "Lsec[H]") && ($8 == "energy[J]"); next}
	{pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; g = m0 * 999 * 0.01 * log(2) / (2 * pi); i = ($1 < 0) ? -$1 : $1; a = 999 * m0 * sqrt(log(2) / (2 * pi * pi * 3e-4)) / 0.4;
		n++; q = l0 + (g / (1 + (a * i))); w = (q * i * i) - (0.5 * l0 * i * i) - (g * ((a * i) - log(1 + (a * i))) / (a * a));
		e[1] = ($7 - q) / (g + l0); if (i > 0) {e[2] = ($6 - (q * $1)) / ((g + l0) * i); e[3] = ($8 - w) / (0.5 * (g + l0) * i * i)} else {e[2] = $6; e[3] = $8}
		for (k = 1; k <= 3; k++) {d = (e[k] < 0) ? -e[k] : e[k]; if (!(d <= v[k])) v[k] = d}}
	END {if (!ok || (n != 121)) print "1 columns"; printf "%.4e Lsec\n%.4e flux\n%.4e energy\n", v[1], v[2], v[3]}' | mbchk "dcsweep flux toroid" 2e-2 3 || status=1
: > "$WORK/dw_ls.txt"
# ∫L dI = λ、∫I dλ = W (Simpson)。巻線 2 個、inductor / mutual / tline / mtl / 表皮効果、B-H 曲線の表、satcells の有無。W は 2 つのポートの経路を組み合わせる
# 物体ごとに 1 つの μ で表の最後まで飽和させると、小信号の L (一様な微分透磁率) は λ の微分と 1 % ほどまで食い違う (刻みによらない) ので、そこだけ 1/20 にして比べる
for c in '' 'satcells = 1'; do
	for b in 'bsat = 0.4' 'bhcurve = 1 10 0.012 30 0.03 60 0.045 100 0.055'; do
		{ grep -E '^(OpenPEEC|title|node|wire)' "$SRC/dcsweep.peec"
			printf 'node = 11 0.002 0.001 -0.03\nnode = 12 0.002 0.0011 -0.03\nwire = 0.002 0.001 -0.03 0.002 0.001 0.03 1e-4 5.8e7 2\nwire = 0.002 0.001 0.03 -0.05 0.001 0.03 1e-4 5.8e7 1\nwire = -0.05 0.001 0.03 -0.05 0.001 -0.03 1e-4 5.8e7 1\nwire = -0.05 0.001 -0.03 0.002 0.0011 -0.03 1e-4 5.8e7 1\n'
			printf 'mrod = 0 0 -0.005 0 0 0.005 0.02 0.01 2 12 2 1034.5071300973\n%s\n%s\nskineffect = 1\ninductor = La 2 20 3e-7\ninductor = Lb 12 0 2e-7\ninductor = Lc 20 24 2.5e-7\nmutual = La Lb 0.5\nmutual = La Lc 0.4\ntline = 24 0 21 0 rlgc 0.3 0.1 2.5e-7 0 1e-10\n' "$b" "$c"
			printf 'mtl = 0.4 0 0 21 22 21 23\nmtl_l = 3e-7 1e-7 2.8e-7\nmtl_c = 1e-10 -2e-11 1e-10\nresistor = 22 0 1e-3\nresistor = 23 0 2e-3\nport = 1 0 50\nport = 11 0 50\nfrequency = 0.1 0.1 0\n'; } > "$WORK/dw_f.peec"
		# 掃引 : (I1, I2) = (0 〜 20, 0)、(0 〜 20, -8)、(0, 0 〜 -8)、(20, 0 〜 -8)
		for v in '1 20 0 1 20' '2 20 -8 1 20' '3 0 -8 2 -8' '4 20 -8 2 -8'; do
			set -- $v
			{ cat "$WORK/dw_f.peec"; printf 'dcbias = 1 %s\ndcbias = 2 %s\ndcsweep = %s 0 %s 200\nend\n' "$2" "$3" "$4" "$5"; } > "$MR"
			rm -f "$WORK/li.csv"
			run mb.peec
			tr -d '\r' < "$WORK/li.csv" | awk -F, -v s="$1" -v q="$4" 'NR > 1 {print s, $1, $(2 * q), $8, $9, $10, ($6 > 0) ? $7 / $6 : 0}'
		done > "$WORK/dw_s.txt"
		awk -v c="$c" -v b="${b%% *}" 'function ab(x) {return (x < 0) ? -x : x}
			$1 != p {k = 0; p = $1} {k++; f[p, k] = $4; w[p, k] = $6; ls[p, k] = $5; l0[p, k] = $3; h = (k == 1) ? -$2 : (k == 2) ? h + $2 : h; u = ((k == 1) || (k == 201)) ? 1 : (k % 2) ? 2 : 4; sl[p] += u * $3; sw[p] += u * $3 * $2; if (k == 2) d[p] = h}
			END {for (s = 1; s <= 4; s++) {sl[s] *= d[s] / 3; sw[s] *= d[s] / 3}
				t = " " c " " b; g = ((c == "") && (b == "bhcurve")) ? 0.05 : 1; for (s = 1; s <= 4; s++) printf "%.4e int L dI, sweep %d%s\n", g * ab(((f[s, 201] - f[s, 1]) / sl[s]) - 1), s, t
				printf "%.4e energy, one current%s\n", g * ab((w[1, 201] / sw[1]) - 1), t
				printf "%.4e energy, two currents%s\n", g * ab(((w[2, 201] - w[2, 1]) / (sw[2] - (8 * (f[4, 201] - f[3, 201])))) - 1), t
				printf "%.4e energy, other path%s\n", ab((w[2, 201] / w[4, 201]) - 1), t
				printf "%.4e Lsec at I = 0%s\n", ab((ls[1, 1] / l0[1, 1]) - 1), t}' "$WORK/dw_s.txt"
		# ほかの巻線の直流があるときの割線の L = 割線の透磁率の線形の芯の L (要素ごとの芯では、物体ごとの値との差が形の違いの分だけ)
		l=$(awk '($1 == 2) && ($2 == 20) {printf "%.10e %.10e", $5, $7 / (16e-7 * atan2(1, 1))}' "$WORK/dw_s.txt")
		if [ -z "$c" ]; then
			{ sed "/^bsat/d; /^bhcurve/d; s/1034.5071300973/${l#* }/" "$WORK/dw_f.peec"; echo end; } > "$MR"
			run mb.peec
			tr -d '\r' < "$csv" | awk -F, -v l="${l% *}" -v b="${b%% *}" 'NR == 2 {e = (l * 0.8 * atan2(1, 1) / $4) - 1; printf "%.4e Lsec, other winding biased %s\n", (e < 0) ? -e : e, b}'
			echo "${b%% *} ${l% *}" >> "$WORK/dw_ls.txt"
		else
			awk -v l="${l% *}" -v b="${b%% *}" '$1 == b {e = (l / $2) - 1; printf "%.4e Lsec, satcells / one mu (1/100) %s\n", 1e-2 * ((e < 0) ? -e : e), b}' "$WORK/dw_ls.txt"
		fi
	done
done | mbchk "dcsweep flux vs L" 5e-4 36 || status=1
# 各行 = その電流の dcbias だけの計算 (芯 2 個、損失と分散、もう 1 つの巻線の直流は一定、掃引と別の周波数)。satcells の有無の両方
for c in '' 'satcells = 1'; do
	{ printf 'OpenPEEC 1 0\ntitle = two windings\n'; mbrect 0.001 0.03 0.03 1; mbrect -0.001 -0.03 0.03 3
		printf 'mrod = 0 0 -0.005 0 0 0.005 0.02 0.01 2 12 2 1000 0.1\nmrod = 0 0 0.01 0 0 0.02 0.02 0.01 2 12 2 501 0 1 lorentz 1e6 500 5e5\nbsat = 0.4\nport = 1 2 50\nport = 3 4 50\nresistor = 1 3 1e6\n%s\n' "$c"; } > "$WORK/dw_b.peec"
	{ cat "$WORK/dw_b.peec"; printf 'dcbias = 1 7\ndcbias = 2 15\ndcsweep = 1 60 -30 3 2e6\nfrequency = 1e5 1e5 0\nend\n'; } > "$MR"
	run mb.peec
	tr -d '\r' < "$WORK/li.csv" | cut -d, -f1-9 | sed '1d; s/,/ /g' > "$WORK/dw_l.txt"
	for i in 60 30 0 -30; do
		{ cat "$WORK/dw_b.peec"; printf 'dcbias = 1 %s\ndcbias = 2 15\nfrequency = 2e6 2e6 0\nend\n' "$i"; } > "$MR"
		run mb.peec
		tr -d '\r' < "$csv" | awk -F, -v i="$i" 'NR > 1 {z = z " " $4 / (16e6 * atan2(1, 1)) " " $3} END {print i z}' OFMT=%.10e CONVFMT=%.10e
	done | tr -d "\r" | paste -d ' ' "$WORK/dw_l.txt" - | awk -v c="$c" 'function ab(x) {return (x < 0) ? -x : x}
		{e = ab($1 - $10); for (k = 2; k <= 5; k++) {d = ab(($k / $(k + 9)) - 1); if (!(d <= e)) e = d} printf "%.4e I=%s %s\n", (NF == 14) ? e : 1, $1, c}'
done | mbchk "dcsweep vs dcbias" 1e-7 8 || status=1
# spice = 1 は dcbias の点のまま。スレッド数によらない。不正な入力は拒否
{ cat "$WORK/dw_b.peec"; printf 'dcbias = 1 7\ndcsweep = 1 -5 5 3\nfrequency = 1e5 1e5 0\nend\n'; } | sed 's/ 0\.1$//; /lorentz/d; s/^title/spice = 1\ntitle/' > "$MR"
for n in 1 4; do
	(cd "$WORK" && "$PEEC" -n $n mb.peec > /dev/null) || dwbad=1
	cp "$WORK/li.csv" "$WORK/dw_$n.csv"
done
cmp -s "$WORK/dw_1.csv" "$WORK/dw_4.csv" || dwbad=1
[ "$(wc -l < "$WORK/dw_1.csv")" -eq 5 ] || dwbad=1
cp "$WORK/peec.cir" "$WORK/dw_a.cir"
sed '/^dcsweep/d' "$MR" > "$WORK/dw_c.peec"
run dw_c.peec
cmp -s "$WORK/peec.cir" "$WORK/dw_a.cir" || dwbad=1
for v in '1 0 1' '1 0 1 0' '1 0 1 1001' '1 1 1 5' '2 0 1 5' '0 0 1 5' '1 0 x 5' '1 0 1 2.5' '1 0 1 5 0' '1 0 1 5 1e5 1' '1 0 1 5\ndcsweep = 1 0 2 5'; do
	sed "s/^dcsweep = .*/dcsweep = $v/" "$SRC/dcsweep.peec" > "$MR"
	(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && dwbad=1
	grep -q 'dcsweep' "$WORK/cf.out" || dwbad=1
done
sed '/^dcbias/d; /^bsat/d' "$SRC/dcsweep.peec" > "$MR"
(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && dwbad=1
grep -q 'dcsweep' "$WORK/cf.out" || dwbad=1
if [ "$dwbad" = 0 ]; then
	printf "%-24s -> OK (other outputs unchanged, -n 1 = -n 4, 12 invalid inputs rejected)\n" "dcsweep guard"
else
	printf "%-24s -> NG\n" "dcsweep guard" >&2
	status=1
fi
# (31) 直流重畳による損失の倍率 (dcloss) : 環状の芯 2 個の steinmetz と iGSE の閉形式。satcells では倍率も場所ごと
for c in '' 'satcells = 1'; do
	# satcells は半径方向の分割を増やす
	sed "s/^bsat.*/&\n$c/" "$SRC/dcloss.peec" | if [ -n "$c" ]; then sed 's/2 24 2  1000/2 24 4  1000/'; else cat; fi > "$MR"
	run mb.peec
	{ grep -A3 '^=== flux density' "$log" | tail -2 | tr -d '\r' | awk '{print "t", $2, $8, $9}'; tr -d '\r' < "$WORK/core.csv"; } | awk -F '[, ]' -v c="$c" '
		function ab(x) {return (x < 0) ? -x : x}
		function pw(x, y) {return exp(y * log(x))}
		function fac(o, h) {return (o == 2) ? ((h < 300) ? (1 + (0.5 * h / 300)) : 1.5) : ((h < 20) ? (1 + (0.01 * h)) : (h < 60) ? (1.2 + (0.02 * (h - 20))) : (h < 200) ? (2 + ((h - 60) / 70)) : 4)}
		$1 == "t" {ts[$2] = $3; tg[$2] = $4; next}
		/^freq/ {ok = ($(NF - 1) == "absHdc[A/m]") && ($NF == "dcfactor") && (NF == 20); next}
		{s[$2] += $6 * $16; g[$2] += $6 * $18; e = ab($20 - fac($2, $19)); if (!(e <= ef)) ef = e;
			d = (c == "") ? hr() : (10 / (2 * pi() * sqrt(($3 ^ 2) + ($4 ^ 2)))); e = ab(($19 / d) - 1); if (!(e <= eh)) eh = e; n++}
		function pi() {return 4 * atan2(1, 1)}
		function hr() {return 10 * sqrt(log(2) / (2 * pi() * pi() * 3e-4))}
		END {a = 1.46; b = 2.75; m0 = 4e-7 * pi(); nq = 20000; for (k = 0; k < nq; k++) ca += pw(cos((k + 0.5) * pi() / (2 * nq)), a); ca *= 2 * pi() / nq;
			ki = 3.2 / (pw(2 * pi(), a - 1) * pw(2, b - a) * ca); wv = ki * pw(2, b) * (pw(0.2, 1 - a) + pw(0.8, 1 - a));
			for (o = 1; o <= 2; o++) {
				q = 0; nr = 2000;
				for (k = 0; k < nr; k++) {
					r = 0.01 + (0.01 * (k + 0.5) / nr); h = (c == "") ? hr() : (10 / (2 * pi() * r)); x = 999 * m0 * h / 0.4;
					q += fac(o, h) * pw(m0 * (1 + (999 / ((1 + x) ^ 2))) / (2 * pi() * r), b) * 2 * pi() * r * 0.01 * 0.01 / nr
				}
				q *= pw(1e5, a);
				printf "%.4e body %d steinmetz %s\n%.4e body %d iGSE %s\n", (s[o] / (3.2 * q)) - 1, o, c, (g[o] / (wv * q)) - 1, o, c;
				printf "%.4e body %d log %s\n", ab((ts[o] / s[o]) - 1) + ab((tg[o] / g[o]) - 1), o, c
			}
			printf "%.4e factor %s\n%.4e absHdc (1/5 of the relative error) %s\n", ok ? ef : 1, c, (n > 0) ? eh / 5 : 1, c}'
done | mbchk "dcloss closed form" 1e-2 16 || status=1
# 倍率以外の列は dcloss なしと同じ。スレッド数、表の外の警告、不正な入力
dlbad=0
sed 's/2 24 2  1000/2 12 2  1000/; s/^corefield = .*/corefield = 3/' "$SRC/dcloss.peec" > "$WORK/dl_s.peec"
sed '/^dcloss/d' "$WORK/dl_s.peec" > "$MR"
run mb.peec
tr -d '\r' < "$WORK/core.csv" > "$WORK/dl_0.csv"
for n in 1 4; do
	(cd "$WORK" && cp "$WORK/dl_s.peec" mb.peec && "$PEEC" -n $n mb.peec > cf.out) || dlbad=1
	cp "$WORK/core.csv" "$WORK/dl_$n.csv"
	grep -q 'beyond the last point' "$WORK/cf.out" && dlbad=1
done
cmp -s "$WORK/dl_1.csv" "$WORK/dl_4.csv" || dlbad=1
tr -d '\r' < "$WORK/dl_1.csv" | awk -F, -v f="$WORK/dl_0.csv" '{getline l < f; n = split(l, x, ","); if (n != 18) bad = 1; for (k = 1; k <= 18; k++) {if ((NR == 1) || ((k != 16) && (k != 18))) {if ($k != x[k]) bad = 1}
	else {d = ($k / (x[k] * $20)) - 1; if (!((d < 1e-8) && (d > -1e-8))) bad = 1}}} END {exit (!bad && (NR > 100)) ? 0 : 1}' || dlbad=1
sed '/^dcloss = 0/d; s/^dcloss = 2.*/dcloss = 2 50 1.5/' "$WORK/dl_s.peec" > "$MR"
run mb.peec
grep -q 'body 2 : the DC field (108.2 A/m) is beyond the last point of dcloss (50 A/m)' "$log" || dlbad=1
tr -d '\r' < "$WORK/core.csv" | awk -F, 'NR > 1 && ($20 + 0) != (($2 == 1) ? 1 : 1.5) {bad = 1} END {exit bad ? 1 : 0}' || dlbad=1
for v in '1 100' '1 100 2 200' '1 0 1' '1 100 2 50 3' '1 100 0' '1 100 -1' '3 100 2' 'x 100 2' '1 100 x' '1 100 2\ndcloss = 1 100 3' nost nodc; do
	case $v in
	nost) sed '/^steinmetz/d; /^corewave/d' "$WORK/dl_s.peec" > "$MR";;
	nodc) sed '/^dcbias/d; /^bsat/d' "$WORK/dl_s.peec" > "$MR";;
	*) sed "/^dcloss = 2/d; s/^dcloss = 0.*/dcloss = $v/" "$WORK/dl_s.peec" > "$MR";;
	esac
	(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && dlbad=1
	grep -q 'dcloss' "$WORK/cf.out" || dlbad=1
done
if [ "$dlbad" = 0 ]; then
	printf "%-24s -> OK (other columns unchanged, -n 1 = -n 4, 12 invalid inputs rejected)\n" "dcloss guard"
else
	printf "%-24s -> NG\n" "dcloss guard" >&2
	status=1
fi
# (32) 場所ごとに飽和した芯のまわりの場 (satfield.peec)
#      直流が小さい極限 : 表面だけで解く実装との、芯による増分の差。棒 (μr = 20、損失あり) と環、地板の有無
sfg='mrod = 0.05 0.02 -0.006  0.053 0.022 0.004  0.02 0.01  2 12 2  200 0.1'
for c in "s/200 0.1\$/20 0.1/" "s/200 0.1\$/20 0.1/; s/^port/groundplane = -0.05\nport/" "s/^mrod.*/$sfg/; s/200 0.1\$/20 0.1/"; do
	sed "$c; s/^dcbias = .*/dcbias = 1 1e-6/; s/^farfield = .*/farfield = 6 8/" "$SRC/satfield.peec" > "$WORK/sf_1.peec"
	sed '/^satcells/d; /^dcbias/d; /^bsat/d; s/  2 12 2  /  6 24 4  /' "$WORK/sf_1.peec" > "$WORK/sf_2.peec"
	sed '/^mrod/d' "$WORK/sf_2.peec" > "$WORK/sf_0.peec"
	for k in 0 1 2; do
		cp "$WORK/sf_$k.peec" "$MR"
		run mb.peec
		for f in near nearpw far farpw pw; do tr -d '\r' < "$WORK/$f.csv" | sed "1d; s/^/$k,$f,/"; done
	done
done | awk -F, '
	function put(id, x, i) {v[$1, id, i] = x + 0; if (i > nv[id]) nv[id] = i}
	function done1(id,   i, a, b, s, t) {s = 0; t = 0;
		for (i = 1; i <= nv[id]; i++) {a = v[1, id, i] - v[0, id, i]; b = v[2, id, i] - v[0, id, i]; s += (a - b) ^ 2; t += b ^ 2}
		printf "%.4e case%d %s |d|=%.4e\n", sqrt(s / t), nc, id, sqrt(t)}
	($1 == 0) && (last != 0) {for (k in nv) done1(k); split("", nv); split("", v); nr = 0; nc++}
	{last = $1 + 0; if ($2 != pf || $1 != pk) nr = 0; pf = $2; pk = $1; nr++}
	$2 ~ /^near/ {for (i = 0; i < 6; i++) {put($2 "E", $(7 + i), (6 * nr) + i - 5); put($2 "H", $(13 + i), (6 * nr) + i - 5)}}
	$2 ~ /^far/ {for (i = 0; i < 4; i++) put($2, $(6 + i), (4 * nr) + i - 3)}
	$2 == "pw" {put("Voc", $5, 1); put("Voc", $6, 2)}
	BEGIN {last = 0; nc = 1}
	END {for (k in nv) done1(k)}' | mbchk "satcells field vs surface" 4e-2 21 || status=1
#      飽和した状態で rot E = -jω μ0 H (中心差分)
for c in 's/a/a/' "s/^mrod.*/$sfg/; s/^dcbias = .*/dcbias = 1 30000/; s/0.03 0.01 0.03/0.02 0.0215 0.012/g; s/0 0.0215 0.005/0.07 0.03 0.012/g" 's/^port/groundplane = -0.05\nport/'; do
	sed "$c; /^farfield/d; /^planewave/d" "$SRC/satfield.peec" |
		awk '$1 != "nearfield" {print; next} {for (a = 0; a < 7; a++) {for (i = 0; i < 3; i++) x[i] = $(3 + i) + ((int(a / 2) == i) && (a < 6) ? ((a % 2) ? -2e-5 : 2e-5) : 0);
			printf "nearfield = %.9g %.9g %.9g %.9g %.9g %.9g 0 0 0\n", x[0], x[1], x[2], x[0], x[1], x[2]}}' > "$MR"
	run mb.peec
	# 芯が本当に飽和しているか (微分透磁率の最小が初めの 1/4 より小さい)
	grep -A2 '^=== DC bias' "$log" | tail -1 | tr -d '\r' | awk '{print "S," (($1 == 1) && ($6 < 0.25 * $5))}'
	tr -d '\r' < "$WORK/near.csv" | sed 1d
done | awk -F, '$1 == "S" {if ($2 != 1) print "1 the core is not saturated"; next}
	{a = nr++ % 7; for (i = 0; i < 6; i++) {e[a, i] = $(5 + i) + 0; h[i] = $(11 + i) + 0}}
	a == 6 {w = 3e6 * 8 * atan2(1, 1) * 16e-7 * atan2(1, 1); s = 0; t = 0;
		for (c = 0; c < 3; c++) {i = (c + 1) % 3; j = (c + 2) % 3;
			for (q = 0; q < 2; q++) {
				r = (e[2 * i, (2 * j) + q] - e[(2 * i) + 1, (2 * j) + q] - e[2 * j, (2 * i) + q] + e[(2 * j) + 1, (2 * i) + q]) / 4e-5;
				x = (q == 0) ? w * h[(2 * c) + 1] : -w * h[2 * c];
				s += (r - x) ^ 2; t += x ^ 2}}
		printf "%.4e |curl E|=%.4e V/m2\n", sqrt(s / t), sqrt(t)}' | mbchk "satcells field curl E" 1e-4 6 || status=1
#      枝に沿った線積分 -∫ΔE・dl = 1 A の端子電圧の増分 (Gauss の 2 点)
sed '/^farfield/d; /^planewave/d; /^nearfield/d' "$SRC/satfield.peec" |
	awk '/^port/ {n = sqrt(1.05); a[0] = 0.2 / n; a[1] = 0.1 / n; a[2] = 1 / n; for (k = 0; k < 3; k++) {c[k] = 0.03 * a[0] * a[k]; u[k] = ((k == 0) ? 0.03 : 0) - c[k]}
			for (i = 0; i <= 24; i++) {t = 8 * atan2(1, 1) * 0.9998 * i / 24;
				for (k = 0; k < 3; k++) {p = (k + 1) % 3; q = (k + 2) % 3; x[i, k] = c[k] + (u[k] * cos(t)) + (((a[p] * u[q]) - (a[q] * u[p])) * sin(t))}}
			for (i = 0; i < 24; i++) for (s = -1; s <= 1; s += 2) {g = 0.5 * (1 + (s / sqrt(3))); l = "";
				for (k = 0; k < 3; k++) l = l sprintf(" %.12g", ((1 - g) * x[i, k]) + (g * x[i + 1, k]));
				print "nearfield =" l l " 0 0 0"}}
		{print}' > "$WORK/sf_1.peec"
sed '/^satcells/d; /^dcbias/d; /^bsat/d; /^mrod/d' "$WORK/sf_1.peec" > "$WORK/sf_0.peec"
for k in 0 1; do
	cp "$WORK/sf_$k.peec" "$MR"
	run mb.peec
	{ sed 1d "$csv"; sed 1d "$WORK/near.csv"; } | tr -d '\r' > "$WORK/sf_n$k.csv"
done
paste -d, "$WORK/sf_n0.csv" "$WORK/sf_n1.csv" | awk -F, '
	NR == 1 {zr = $10 - $3; zi = $11 - $4; next}
	{j = int(NR / 2); for (k = 0; k < 3; k++) {x[NR % 2, k] = $(2 + k); r[NR % 2, k] = $(23 + k + k) - $(5 + k + k); m[NR % 2, k] = $(24 + k + k) - $(6 + k + k)}}
	NR % 2 {for (k = 0; k < 3; k++) {l = (x[1, k] - x[0, k]) * sqrt(3) / 2; sr -= l * (r[0, k] + r[1, k]); si -= l * (m[0, k] + m[1, k])}}
	END {printf "%.4e dZ=%.6e%+.6ej\n", sqrt(((sr - zr) ^ 2) + ((si - zi) ^ 2)) / sqrt((zr ^ 2) + (zi ^ 2)), sr, si}' | mbchk "satcells field EMF" 5e-4 1 || status=1
#      相反性 : 平面波の開放電圧と、遠方界の E
for c in 's/a/a/' "s/^mrod.*/$sfg/; s/^dcbias = .*/dcbias = 1 30000/" 's/^port/groundplane = -0.05\nport/'; do
	sed "$c; /^nearfield/d; s/^frequency = .*/frequency = 3e6 3e9 1/" "$SRC/satfield.peec" > "$MR"
	run mb.peec
	{ tr -d '\r' < "$WORK/pw.csv" | awk -F, 'NR > 1 {print "V", $2, $3, $4}'; tr -d '\r' < "$WORK/far.csv" | awk -F, '($2 == 50) && ($3 == 20) {print "F", $1, $4, $5}'; } |
		awk '$1 == "V" {k = $2 + 0; vr[k] = $3; vi[k] = $4}
		$1 == "F" {k = $2 + 0; s = 1e-7 * 8 * atan2(1, 1) * k; er = $4 / s; ei = -$3 / s; printf "%.4e f=%g Voc=%.6e%+.6ej\n", sqrt(((vr[k] - er) ^ 2) + ((vi[k] - ei) ^ 2)) / sqrt((er * er) + (ei * ei)), k, vr[k], vi[k]}'
done | mbchk "satcells reciprocity" 1e-7 6 || status=1
#      分散のある芯 (ferrite.peec に直流 1 μA と satcells) : ΔL(f) = Σ μ0 (μr(f) - 1) h ln(ro/ri)/2π。μ' > 0 (複素対称の分解) と μ' < 0 (LU) の両方
sed 's/ 2 24 2  / 2 24 3  /; s/^port/bsat = 0.4 1\nbsat = 0.4 2\ndcbias = 1 1e-6\nsatcells = 1\nport/; s/^frequency = .*/frequency = 1e6 1.1e7 5/' "$SRC/ferrite.peec" > "$WORK/sf_1.peec"
sed '/^mrod/d; /^bsat/d; /^dcbias/d; /^satcells/d' "$WORK/sf_1.peec" > "$WORK/sf_0.peec"
for k in 0 1; do
	cp "$WORK/sf_$k.peec" "$MR"
	run mb.peec
	sed 1d "$csv" | tr -d '\r' > "$WORK/sf_z$k.csv"
done
paste -d, "$WORK/sf_z0.csv" "$WORK/sf_z1.csv" | awk -F, '
	{f = $2; w = 8 * atan2(1, 1) * f; f2 = 2.5e6; u = (f2 * f2) - (f * f); d = (u * u) + (f * f * 4e12);
	a = (1500 * f2 * f2 * u / d) + (799 / (1 + ((f / 8e5) ^ 2))); b = -(1500 * f2 * f2 * f * 2e6 / d) - (799 * (f / 8e5) / (1 + ((f / 8e5) ^ 2)));
	c = 4 + (90 / (1 + ((f / 2e7) ^ 2))) + (30 / (1 + ((f / 3e8) ^ 2))); e = -(90 * (f / 2e7) / (1 + ((f / 2e7) ^ 2))) - (30 * (f / 3e8) / (1 + ((f / 3e8) ^ 2)));
	k1 = 2e-7 * 0.01 * log(2); k2 = 2e-7 * 0.006 * log(1.875); lr = (k1 * a) + (k2 * c); li = (k1 * b) + (k2 * e);
	if (a + 1 < 0) neg = 1; else pos = 1;
	xr = ($11 - $4) / w; xi = -($10 - $3) / w;
	printf "%.4e f=%g mu1=%.4g L=%.5e%+.5ej\n", sqrt(((xr - lr) ^ 2) + ((xi - li) ^ 2)) / sqrt((lr * lr) + (li * li)), f, a + 1, xr, xi}
	END {if (!neg || !pos) print "1 the sweep misses the resonance"}' | mbchk "satcells mu(f) (exact)" 2e-2 6 || status=1
sfbad=0
cp "$SRC/satfield.peec" "$MR"
for n in 1 4; do
	(cd "$WORK" && "$PEEC" -n $n mb.peec > /dev/null) || sfbad=1
	for f in zin near nearpw far farpw pw; do cp "$WORK/$f.csv" "$WORK/sf_$f$n.csv"; done
done
for f in zin near nearpw far farpw pw; do cmp -s "$WORK/sf_${f}1.csv" "$WORK/sf_${f}4.csv" || sfbad=1; done
if [ "$sfbad" = 0 ]; then
	printf "%-24s -> OK (near / nearpw / far / farpw / pw : -n 1 = -n 4)\n" "satcells field threads"
else
	printf "%-24s -> NG\n" "satcells field threads" >&2
	status=1
fi
# (33) 直流の磁界 (dcfield) : 飽和した球 (dcfield.peec) の閉形式
cp "$SRC/dcfield.peec" "$MR"
run mb.peec
tr -d '\r' < "$WORK/bdc.csv" | awk -F, 'NR > 1 {
	pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; a = 0.01; t = pi * 0.9999 / 96; h0 = 96 * 4e5 * sin(t) / (cos(t) * cos(t)) / (2 * pi);
	lo = 0; hi = h0; for (k = 0; k < 200; k++) {h = 0.5 * (lo + hi); x = 199 * m0 * h / 0.4; j = 0.4 * x / (1 + x); if (h + (j / (3 * m0)) > h0) hi = h; else lo = h}
	r = sqrt(($1 * $1) + ($2 * $2) + ($3 * $3)); q = j * a * a * a / 3; s = 0;
	for (c = 1; c <= 3; c++) {
		b = (c == 3) ? ((r < a) ? (m0 * h) + j : (m0 * h0) - (q / (r ^ 3))) : 0;
		if (r > a) b += 3 * q * $3 * $c / (r ^ 5);
		s += ($(3 + c) - b) ^ 2; t2 += b * b}
	printf "%.4e r=%g |B|=%.5e\n", sqrt(s / t2), r, $7; t2 = 0}' | mbchk "dcfield sphere (exact)" 3e-3 5 || status=1
#      環状の芯 (物体ごとの μ)。|H| の実効値 = I/2π √(2π h ln(ro/ri)/体積)
{
	grep -E '^(OpenPEEC|title|node|wire|port)' "$SRC/ferrite.peec"
	printf 'mrod = 0 0 -0.012  0 0 -0.002  0.02 0.01  2 24 2  1000\nbsat = 0.4\ndcbias = 1 10\ndcfield = 1\nfrequency = 1e4 1e4 0\n'
	for q in '0.012 0.003 -0.007' '0 0.0155 -0.006' '-0.018 0.002 -0.009' '0.03 0 -0.007'; do echo "nearfield = $q $q 0 0 0"; done
	echo end
} > "$MR"
run mb.peec
tr -d '\r' < "$WORK/bdc.csv" | awk -F, 'NR > 1 {pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; hr = 10 * sqrt(log(2) / (2 * pi * pi * 3e-4)); x = 999 * m0 * hr / 0.4; r = sqrt(($1 * $1) + ($2 * $2));
	b = 20 * 1e-7 / r; if (r < 0.02) b *= 1 + (999 / (1 + x)); printf "%.4e r=%g |B|=%.5e\n", sqrt((($4 + (b * $2 / r)) ^ 2) + (($5 - (b * $1 / r)) ^ 2) + ($6 ^ 2)) / b, r, $7}' |
	mbchk "dcfield toroid" 1e-2 4 || status=1
#      satcells : 直流を 1 % 変えたときの B の差 = 動作点での交流の B (near.csv)。要素の重心では sat.csv の B
for c in 's/a/a/' 's/^port/groundplane = -0.05\nport/'; do
	for i in 3000 2985 3015; do
		sed "$c; s/200 0.1\$/200/; s/^dcbias = .*/dcbias = 1 $i\ndcfield = 1/; /^farfield/d; /^planewave/d; s/^frequency = .*/frequency = 1e5 1e5 0/" "$SRC/satfield.peec" > "$MR"
		run mb.peec
		tr -d '\r' < "$WORK/bdc.csv" | sed "1d; s/^/$i,/"
	done
	run mb.peec
	sed "$c; s/200 0.1\$/200/; s/^dcbias = .*/dcbias = 1 3000/; /^farfield/d; /^planewave/d; s/^frequency = .*/frequency = 1e5 1e5 0/" "$SRC/satfield.peec" > "$MR"
	run mb.peec
	tr -d '\r' < "$WORK/near.csv" | sed '1d; s/^/n,/'
done | awk -F, '
	$1 != p {k = 0; p = $1} {k++}
	$1 != "n" {for (c = 1; c <= 3; c++) b[$1, k, c] = $(4 + c); next}
	{s = 0; t = 0; u = 0; for (c = 1; c <= 3; c++) {d = (b[3015, k, c] - b[2985, k, c]) / 30; h = 16e-7 * atan2(1, 1) * $(10 + (2 * c)); s += (d - h) ^ 2; t += h * h; u += ((b[3000, k, c] / 3000) - h) ^ 2}
	if (!(u > 1e-4 * t)) print "1 the core is not saturated"; printf "%.4e |dB/dI|=%.5e T/A\n", sqrt(s / t), sqrt(t)}' > "$WORK/dcf.txt"
sed 's/200 0.1$/200/; /^nearfield/d; /^farfield/d; /^planewave/d' "$SRC/satfield.peec" > "$WORK/dcf.peec"
cp "$WORK/dcf.peec" "$MR"
run mb.peec
tr -d '\r' < "$WORK/sat.csv" | awk -F, '(NR == 2) || (NR == 40) || (NR == 100)' > "$WORK/dcf.csv"
awk -F, '{printf "nearfield = %s %s %s %s %s %s 0 0 0\n", $2, $3, $4, $2, $3, $4} END {print "dcfield = 1"}' "$WORK/dcf.csv" > "$WORK/dcf_n.txt"
sed "/^dcbias/r $WORK/dcf_n.txt" "$WORK/dcf.peec" > "$MR"
run mb.peec
tr -d '\r' < "$WORK/bdc.csv" | sed 1d | paste -d, "$WORK/dcf.csv" - | awk -F, '{s = 0; t = 0; for (c = 1; c <= 3; c++) {s += ($(5 + c) - $(15 + c)) ^ 2; t += $(5 + c) ^ 2} printf "%.4e cell B=%.5e\n", sqrt(s / t), sqrt(t)}' |
	cat "$WORK/dcf.txt" - > "$WORK/dcf_1.txt"
#      要素の中 (重心のまわり ±0.2 mm) で div B = 0。目安の大きさは |B| / 10 mm
awk -F, '{for (a = 0; a < 6; a++) {for (c = 0; c < 3; c++) x[c] = $(2 + c) + ((int(a / 2) == c) ? ((a % 2) ? -2e-4 : 2e-4) : 0); printf "nearfield = %.12g %.12g %.12g %.12g %.12g %.12g 0 0 0\n", x[0], x[1], x[2], x[0], x[1], x[2]}} END {print "dcfield = 1"}' "$WORK/dcf.csv" > "$WORK/dcf_n.txt"
sed "/^dcbias/r $WORK/dcf_n.txt" "$WORK/dcf.peec" > "$MR"
run mb.peec
tr -d '\r' < "$WORK/bdc.csv" | awk -F, 'NR > 1 {a = (NR - 2) % 6; c = int(a / 2); if (a == 0) d = g = 0; v = $(4 + c); if (a % 2) {d += (u - v) / 4e-4; g += ((u - v) / 4e-4) ^ 2} else u = v;
	if (a == 5) {if (!(sqrt(g) > 1e-3 * $7 / 0.01)) print "1 the field in the cell is uniform"; printf "%.4e div B (B=%.5e)\n", d * 0.01 / $7, $7}}' |
	cat "$WORK/dcf_1.txt" - | mbchk "dcfield vs near" 1e-5 10 || status=1
#      ほかの出力を変えない。スレッド数、不正な入力
dfbad=0
for d in dcfield satfield; do
	sed '/^farfield/d; /^planewave/d; /^dcfield/d' "$SRC/$d.peec" > "$MR"
	rm -f "$WORK/bdc.csv"
	run mb.peec
	[ ! -e "$WORK/bdc.csv" ] || dfbad=1
	for f in zin near; do cp "$WORK/$f.csv" "$WORK/df_$f.csv"; done
	sed 's/^port/dcfield = 1\nport/' "$MR" > "$WORK/dcf.peec"
	cp "$WORK/dcf.peec" "$MR"
	for n in 1 4; do
		(cd "$WORK" && "$PEEC" -n $n mb.peec > /dev/null) || dfbad=1
		cp "$WORK/bdc.csv" "$WORK/df_$n.csv"
		for f in zin near; do cmp -s "$WORK/$f.csv" "$WORK/df_$f.csv" || dfbad=1; done
	done
	cmp -s "$WORK/df_1.csv" "$WORK/df_4.csv" || dfbad=1
done
for v in 's/^dcfield = .*/dcfield = 2/' 's/^dcfield = .*/dcfield = 1 1/' '/^nearfield/d' '/^dcbias/d; /^bsat/d'; do
	sed "$v" "$SRC/dcfield.peec" > "$MR"
	(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && dfbad=1
	grep -q 'dcfield' "$WORK/cf.out" || dfbad=1
done
if [ "$dfbad" = 0 ]; then
	printf "%-24s -> OK (other outputs unchanged, -n 1 = -n 4, 4 invalid inputs rejected)\n" "dcfield threads/guard"
else
	printf "%-24s -> NG\n" "dcfield threads/guard" >&2
	status=1
fi
# (34) 飽和するインダクタの SPICE モデル (dcspice) : li.cir だけを読み、電流 I(x) (x = 節点 f の電圧) を式のとおりに計算する
cat > "$WORK/licir.awk" <<'EOF'
function ab(x) {return (x < 0) ? -x : x}
function inum(s) {gsub(/[()]/, "", s); return s + 0}
function cur(x,  k, s) {s = A + (B * x); for (k = 1; k <= nk; k++) s += C[k] * ab(x - X[k]); return s}
{sub(/\r$/, "")}
FILENAME ~ /li\.cir$/ {
	if (/^\.subckt PEECLSAT p n$/) ok++; if (/^\.ends PEECLSAT$/) ok++
	if ($1 == "Rs") {R = $4 + 0; if ($2 " " $3 == "p a") ok++}
	if ($1 == "Gf") {if ($0 == "Gf 0 f a n 1") ok++}
	if ($1 == "Cf") {F = $4 + 0; if ($2 " " $3 == "f 0") ok++}
	if ($1 == "Bl") {if ($0 !~ /^Bl a n I=\([^()]*\)\+\([^()]*\)\*V\(f\)$/) ok = -99; s = $4; sub(/^I=/, "", s); i = index(s, ")+("); A = inum(substr(s, 1, i)); s = substr(s, i + 2); B = inum(substr(s, 1, index(s, ")")))}
	if (/^\+/) {if ($0 !~ /^\+\+\([^()]*\)\*abs\(V\(f\)-\([^()]*\)\)$/) ok = -99; s = substr($0, 3); nk++; C[nk] = inum(substr(s, 1, index(s, ")"))); i = index(s, "V(f)-("); X[nk] = inum(substr(s, i + 5))}
	next
}
EOF
cp "$SRC/dcspice.peec" "$MR"
run mb.peec
l0=$(sed '/^mrod/d; /^bsat/d; /^dc/d' "$SRC/dcspice.peec" > "$WORK/ls_0.peec"; cd "$WORK"; "$PEEC" ls_0.peec > /dev/null; tail -1 zin.csv | tr -d '\r' | awk -F, '{printf "%.12e", $4 / (8e5 * atan2(1, 1))}')
# 階段電圧 1 V の応答 (4 次の Runge-Kutta)。e は 1 us 毎 20 us までの、最大電流に対する差
awk -v l0="$l0" "$(cat "$WORK/licir.awk")"'
	function lc(i) {return (l0 + (g / (1 + (a * ab(i))))) * i}
	function ld(i) {return l0 + (g / ((1 + (a * ab(i))) ^ 2))}
	function di(i) {return (1 - (R * i)) / ld(i)}
	function dx(x) {return (1 - (R * cur(x))) / F}
	END {pi = 4 * atan2(1, 1); m0 = 4e-7 * pi; g = m0 * 999 * 0.01 * log(2) / (2 * pi); a = 999 * m0 * sqrt(log(2) / (2 * pi * pi * 3e-4)) / 0.4; h = 5e-8; i = x = 0; m = 1 / R
		for (n = 1; n <= 400; n++) {
			k1 = di(i); k2 = di(i + (0.5 * h * k1)); k3 = di(i + (0.5 * h * k2)); k4 = di(i + (h * k3)); i += h * (k1 + (2 * k2) + (2 * k3) + k4) / 6
			k1 = dx(x); k2 = dx(x + (0.5 * h * k1)); k3 = dx(x + (0.5 * h * k2)); k4 = dx(x + (h * k3)); x += h * (k1 + (2 * k2) + (2 * k3) + k4) / 6
			d = ab(cur(x) - i) / m; if (!(d <= e)) e = d
			if (n == 200) printf "%.4e I(10 us) = %.4f A\n", ab((cur(x) / i) - 1), i
		}
		printf "%.4e step response\n", ((ok == 5) && (nk == 119)) ? e : 1
		for (i = -57.5; i < 100; i += 5) {d = ab(cur(lc(i) / F) - i) / 60; if ((i < 60) && !(d <= q)) q = d; if ((i > 60) && !(d <= u)) u = d}
		printf "%.4e I(flux)\n%.4e beyond the table, to 100 A (1/10)\n", q, u / 10}' "$WORK/li.cir" | mbchk "dcspice toroid" 2e-2 4 || status=1
# 表の点と一致、傾き = 小信号の L、Rs = 直流の抵抗。掃引の向き、負の側だけ、0 をまたぐ範囲、2 つ目の巻線の直流 (奇関数でない)、satcells
for v in '1 0 60 60|0' '1 60 0 60|0' '1 -60 0 60|0' '1 -20 60 80|0' '1 60 15 45|0' '1 -40 60 100|7' '1 50 -50 100|-7|satcells = 1'; do
	o=${v#*|}; b=${o%%|*}; c=
	[ "$o" = "$b" ] || c=${o#*|}
	{ sed '/^frequency/d; /^dcsweep/d; /^end/d' "$SRC/dcspice.peec"; printf 'node = 11 0.002 0.001 -0.03\nnode = 12 0.002 0.0011 -0.03\nwire = 0.002 0.001 -0.03 0.002 0.001 0.03 1e-4 5.8e7 2\nwire = 0.002 0.001 0.03 -0.05 0.001 0.03 1e-4 5.8e7 1\nwire = -0.05 0.001 0.03 -0.05 0.001 -0.03 1e-4 5.8e7 1\nwire = -0.05 0.001 -0.03 0.002 0.0011 -0.03 1e-4 5.8e7 1\nresistor = 1 11 1e6\nport = 11 12 50\ndcbias = 2 %s\ndcsweep = %s\n%s\nfrequency = 1e5 1e5 0\nend\n' "$b" "${v%%|*}" "$c"; } > "$MR"
	rm -f "$WORK/li.csv" "$WORK/li.cir"
	run mb.peec
	tr -d '\r' < "$WORK/li.csv" | sed '1d; s/,/ /g' > "$WORK/ls_t.txt"
	awk -v t="$v" "$(cat "$WORK/licir.awk")"'
		{n++; I[n] = $1; L[n] = $2; Q[n] = $8; r = $3; if ($1 == 0) q0 = $8; if (ab($1) > im) im = ab($1)}
		END {for (k = 1; k <= n; k++) {x = (Q[k] - q0) / F; d = ab(cur(x) - I[k]) / im; if (!(d <= e)) e = d
				if ((k > 1) && (k < n)) {y = (Q[k - 1] - q0) / F; z = (Q[k + 1] - q0) / F; s = ((cur((x + z) / 2) - cur((x + y) / 2)) * L[k] / (F * (z - y) / 2)) - 1; w += s; nw++}}
			printf "%.4e table %s\n%.4e mean slope x L - 1 (1/1e6) %s\n%.4e Rs %s\n", (ok == 5) ? e : 1, t, 1e-6 * ab(w / nw), t, ab((R / r) - 1), t}' "$WORK/li.cir" "$WORK/ls_t.txt"
done | mbchk "dcspice vs li.csv" 1e-8 21 || status=1
# ほかの出力を変えない。スレッド数によらない。不正な入力は拒否
lsbad=0
cp "$SRC/dcspice.peec" "$MR"
for n in 1 4; do
	(cd "$WORK" && "$PEEC" -n $n mb.peec > /dev/null) || lsbad=1
	cp "$WORK/li.cir" "$WORK/ls_$n.cir"
done
cmp -s "$WORK/ls_1.cir" "$WORK/ls_4.cir" || lsbad=1
cp "$WORK/li.csv" "$WORK/ls_li.csv"
cp "$csv" "$WORK/ls_z.csv"
sed '/^dcspice/d' "$SRC/dcspice.peec" > "$MR"
rm -f "$WORK/li.cir"
run mb.peec
[ ! -e "$WORK/li.cir" ] || lsbad=1
cmp -s "$WORK/li.csv" "$WORK/ls_li.csv" || lsbad=1
cmp -s "$csv" "$WORK/ls_z.csv" || lsbad=1
for v in 's/^dcspice = .*/dcspice = 2/' 's/^dcspice = .*/dcspice = 1 1/' '/^dcsweep/d' 's/^dcsweep = .*/dcsweep = 1 5 60 55/; s/^port = .*/port = 1 2 50\nport = 2 1 50\ndcbias = 2 3/'; do
	sed "$v" "$SRC/dcspice.peec" > "$MR"
	(cd "$WORK" && "$PEEC" -n 1 mb.peec > cf.out 2>&1) && lsbad=1
	grep -q 'dcspice' "$WORK/cf.out" || lsbad=1
done
if [ "$lsbad" = 0 ]; then
	printf "%-24s -> OK (other outputs unchanged, -n 1 = -n 4, 4 invalid inputs rejected)\n" "dcspice threads/guard"
else
	printf "%-24s -> NG\n" "dcspice threads/guard" >&2
	status=1
fi
# SPICE の読み戻し、μr = 1 は磁性体なしとビット一致、スレッド数によらない
sed 's/^title/spice = 1\ntitle/; s/^frequency = .*/frequency = 1e3 1e5 1/' "$SRC/mball.peec" > "$WORK/mb_sp.peec"
spexp "mball spice reimport" "$WORK/mb_sp.peec"
mbbad=''
# (4 番目と 5 番目は透磁率の分散 : 材料が 1 種類 = 三重対角、2 種類 = LU)
for m in '' '1' '1000 0.3' '11 0 1 lorentz 1e4 6 3e3 1e3 4' '11 0 1 1e3'; do
	for t in 1 4; do
		b=''; if [ -n "$m" ]; then b="mball = 0 0 0 1 3 $m\nmrod = 5 0 0 6 0 0 1 0.5 2 12 2 $([ "$m" = "11 0 1 1e3" ] && echo 50 || echo "$m")\nmprism = 5 5 0 1 0 0 0 1 0 1 0.7 $m\nmpath = line 0 0 1 0 0 1"; fi
		sed "s/^mball = .*/$b/" "$SRC/mball.peec" > "$MR"
		(cd "$WORK" && "$PEEC" -n $t mb.peec > /dev/null)
		cat "$csv" "$WORK/peec.s2p" > "$WORK/mb_t$t.csv"
	done
	cmp -s "$WORK/mb_t1.csv" "$WORK/mb_t4.csv" || mbbad="$mbbad threads($m)"
	[ -n "$m" ] || cp "$WORK/mb_t1.csv" "$WORK/mb_t0.csv"
	if [ "$m" = 1 ]; then cmp -s "$WORK/mb_t0.csv" "$WORK/mb_t1.csv" || mbbad="$mbbad mur=1"; fi
	if [ "$m" = '1000 0.3' ] && cmp -s "$WORK/mb_t0.csv" "$WORK/mb_t1.csv"; then mbbad="$mbbad no-effect"; fi
done
if [ -z "$mbbad" ]; then
	printf "%-24s -> OK (mu_r = 1 = no body, -n 1 = -n 4)\n" "mball noop / threads"
else
	printf "%-24s -> NG (%s)\n" "mball noop / threads" "$mbbad" >&2
	status=1
fi
# 粗い分割の警告は、近いときだけ出る
mbw=''
for d in '0.4 6' '0 6' '0 20'; do
	sed -e "s/^mball = .*/mball = 0 0 0 1 ${d#* } 10/" -e "s/^helix = 0 0 0.4  0 0 1  1.3018587 0 0.4/helix = 0 0 ${d% *}  0 0 1  $(awk -v z="${d% *}" 'BEGIN {print (z > 0) ? 1.3 : 1.05}') 0 ${d% *}/" "$SRC/mball.peec" > "$MR"
	# 細かい分割は面の数だけを上限で確かめる (解くのは粗い 2 つ)
	[ "$d" = '0 20' ] && sed -i.bak 's/^mball = .*/mball = 0 0 0 1 21 10/' "$MR"
	(cd "$WORK" && "$PEEC" -n 2 mb.peec > mb.out 2>&1) || true
	mbw="$mbw$(grep -c 'warning : mball.*closer' "$WORK/mb.out" || true)$(grep -c 'too many surface panels' "$WORK/mb.out" || true) "
done
# (9) の長いパネルと (10) の短い棒、(11) の薄い円板 (磁性体なし / あり)
mbw="$mbw$(tr '\n' ' ' < "$WORK/mb_long.txt")$(tr '\n' ' ' < "$WORK/mb_thin.txt")"
# 物体どうしが近いとき (すき間 0.05) と離れているとき (1.5)
for d in 3.05 4.5; do
	sed "s/^mball = .*/mball = 0 0 -2 0.5 2 10\nmball = 0 0 -$d 0.5 2 10/" "$SRC/mball.peec" > "$MR"
	(cd "$WORK" && "$PEEC" -n 2 mb.peec > mb.out 2>&1) || true
	mbw="$mbw$(grep -c 'warning : m.*closer to each other' "$WORK/mb.out" || true) "
done
# 使えない指定
mbbad=''
n=0
mbg() {
	n=$((n + 1))
	sed "$1" "$SRC/mball.peec" > "$MR"
	(cd "$WORK" && "$PEEC" -n 1 mb.peec > mb.out 2>&1) && mbbad="$mbbad $n"
	grep -q "\*\*\*.*\(mball\|mrod\|mprism\|mpath\).*$2" "$WORK/mb.out" || mbbad="$mbbad $n"
}
for o in 'retardation = 1' 'capacitance = 1\nbasis = 1' 'compression = 1'; do mbg "s/^title/$o\ntitle/" requires; done
mbg 's/^title/spice = 1\ntitle/; s/^mball = .*/& 0.1/' requires
mbg 's/^title/spice = 1\ntitle/; s/^mball = .*/& 0 5 1e6/' 'no dispersion with spice'
mbg 's/^mball = .*/& 0 5/'
mbg 's/^mball = .*/& 0.1 5 1e6/'
mbg 's/^mball = .*/& 0 5 1e6 4/' 'sum of pole'
mbg 's/^mball = .*/& 0 5 1e6 5 sigma 1/' 'only Debye and Lorentz'
mbg 's/^mball = .*/& 0 5 1e6 5 drude 1e6 1e5/' 'only Debye and Lorentz'
mbg 's/^mball = .*/mball = 0 0 0 1 3 0.5/'
mbg 's/^mball = .*/mball = 0 0 0 1 3 1O/'
mbg 's/^mball = .*/mball = 0 0 0 1 0 10/'
mbg 's/^mball = .*/mrod = 0 0 -1 0 0 1 0.5 0.6 4 12 2 10/'
mbg 's/^mball = .*/&\nmball = 0 0 0 0.5 2 10/' 'inside another'
mbg 's/^mball = .*/&\nmball = 1.5 0 0 0.6 2 10/' 'crosses #1 (keep them apart)'
mbg 's/^mball = .*/&\nmball = 1.5 0 0 0.5 2 10/' 'touches or crosses #1 (keep'
mbg 's/^mball = .*/mball = 0 0 0 1.4 3 10/' 'contains a conductor'
mbg 's/^mball = .*/mball = 1.3 0 0.4 0.05 2 10/' 'contains a conductor'
mbg 's/^mball = .*/mrod = 1.4 0 0 1.4 0 0.399 0.3 0 2 12 2 10/' 'contains a conductor'
mbg 's/^mball = .*/&\nplate = 4 -2 -2 0 4 0 0 0 4 1e-3 5.8e7 1 1\nmball = 4 0.1 0.2 0.3 2 10/' 'contains a conductor'
# 細い棒が、セルの中心線からも縁からも離れた所で板を貫く (多面体の辺と板の交差だけで分かる)
mbg 's/^mball = .*/&\nplate = 4 -2 -2 0 4 0 0 0 4 1e-3 5.8e7 1 1\nmrod = 3.5 0.5 0.4 4.5 0.5 0.4 0.1 0 2 12 1 10/' 'contains a conductor'
# 狭いすき間で向かい合う端面 : 軸の分割が足りない (自分 / 相手の側)、すき間が狭すぎる
mbg 's/^mball = .*/mrod = 0 0 -3 0 0 -1 0.9 0 2 12 2 10\nmrod = 0 0 -0.999 0 0 1 0.9 0 4 12 2 10/' '#1 : 2 axial divisions .* use 4 or more'
mbg 's/^mball = .*/mrod = 0 0 -3 0 0 -1 0.9 0 4 12 2 10\nmrod = 0 0 -0.999 0 0 1 0.9 0 3 12 2 10/' '#2 : 3 axial divisions .* use 4 or more'
mbg 's/^mball = .*/mrod = 0 0 -3 0 0 -1 0.9 0 4 12 2 10\nmrod = 0 0 -0.99995 0 0 1 0.9 0 4 12 2 10/' 'too narrow'
# 誘電体ブリックと重なる (接するのはよい : (13) の相反)
mbg 's/^title/capacitance = 1\ndielectric = 0.99 -0.5 -0.5 1 0 0 0 1 0 1 4 1 1 1\ntitle/' 'overlaps a dielectric brick'
# 多角形の押し出し : mbp <mpath の点> <メッセージ> [mprism の行の u v の軸、厚さ、辺長]
mbp() { mbg "s/^mball = .*/mprism = 5 0 0 ${3:-1 0 0 0 1 0 1 0.5} 10\nmpath = $1/" "$2"; }
mbp 'line 0 0 1 0' 'at least 3 points'
mbp 'line 0 0 1 0 1' 'data'
mbp 'arc 0 0 1 0 360 3' 'data'
mbp 'line 0 0 1 1 1 0 0 1' 'crosses itself'
mbp 'line 0 0 2 0 1 0 1 1' 'turns back'
mbp 'line 0 0 2 0 2 1 1 1 1 1e-5 0.9 1' 'touch or are closer'
mbp 'line 0 0 1 0 0 1' 'data' '1 0 0 1 1 0 1 0.5'
mbp 'line 0 0 1 0 0 1' 'too many panels' '1 0 0 0 1 0 1 0.01'
mbp 'line -9 -9 9 -9 9 9 -9 9' 'contains a conductor' '1 0 0 0 1 0 1 9'
mbp 'line 0 0 1 0 0 1\nmball = 5.3 0.3 0.5 0.05 1 10' '#2 and #1 touch, cross or contain'
mbp 'line 0 0 1 0 0 1\nmprism = 5 0 1 1 0 0 0 1 0 1 0.5 10\nmpath = line 0 0 1 0 0 1' '#1 and #2 touch, cross or contain'
mbp 'line 0 0 1 0 0 1\ncapacitance = 1\ndielectric = 5.2 0.2 0.9 9 0 0 0 9 0 1 4 1 1 1' 'overlaps a dielectric brick'
mbp 'line 0 0 1 0 0 1\ngroundplane = -1' 'behind a ground plane' '0 1 0 1 0 0 1.5 0.5'
mbg 's/^mball = .*/&\nmpath = line 0 0 1 0 0 1/' 'must follow'
# 窓 : 外形の外、外形・ほかの窓との接触と交差、窓の中の窓、点が足りない (窓 / 外形)、外形を囲む窓、導体が芯を貫く
mbq='line 0 0 4 0 4 4 0 4\nmpath = hole\nmpath ='
mbp "$mbq line 5 1 6 1 6 2" 'a hole must lie inside'
mbp "$mbq line 1 1 5 1 5 2 1 2" 'crosses itself'
mbp "$mbq line 1 0 2 1 1 1" 'touch or are closer'
mbp "$mbq line 1 1 3 1 3 3 1 3\nmpath = hole\nmpath = line 1.5 1.5 2 1.5 2 2" 'a hole must lie inside'
mbp "$mbq line 1 1 3 1 3 3 1 3\nmpath = hole\nmpath = line 2 2 3.5 2 3.5 2.5 2 2.5" 'crosses itself'
mbp "$mbq line 1 1 3 1" 'at least 3 points'
mbp "$mbq hole\nmpath = line 1 1 3 1 3 3 1 3" 'at least 3 points'
mbp 'hole\nmpath = line 0 0 1 0 0 1' 'the outline is empty'
mbp "line 0 0 1 0 1 1 0 1\nmpath = hole\nmpath = line -1 -1 2 -1 2 2 -1 2" 'a hole must lie inside'
mbp "$(awk 'BEGIN {s = "line 0 0 40 0 40 1 0 1"; for (i = 1; i < 18; i++) s = s "\\nmpath = hole\\nmpath = line " i " 0.3 " (i + 0.5) " 0.3 " i " 0.7"; print s}')" 'more than 16 holes'
mbp 'line -9 -9 9 -9 9 9 -9 9\nmpath = hole\nmpath = line -8 -8 -7 -8 -7 -7' 'contains a conductor' '1 0 0 0 1 0 1 9'
# 地板の裏へはみ出す (1 枚 / 平行な 2 枚目)
mbg 's/^title/groundplane = -0.9\ntitle/' 'behind a ground plane'
mbg 's/^title/groundplane = -3\ngroundplane = 0.9\ntitle/' 'behind a ground plane'
# 透磁率の表 : mbt <表の内容> <メッセージ> [<deck の追加の語>]。掃引は 1 kHz の 1 点
mbt() {
	printf "$1" > "$WORK/mb_tab.txt"
	mbg "s/^mball = .*/mball = 0 0 0 1 3 table mb_tab.txt $3/" "$2"
}
mbt '1e2 10 1\n9e2 10 1\n' 'outside the permeability table'
mbt '1e2 10 1\n1e4 10 1\n' 'outside the permeability table' MHz
mbt '1e2 10 1\n1e4 10 1\n' '' mhz
mbt '1e2 10 1\n1e4 10 -1\n' 'line 2 : mu.* negative'
mbt '1e4 10 1\n1e2 10 1\n' 'line 2 : frequencies'
mbt '1e2 10\n1e4 10 1\n' 'line 1 : three columns'
mbt '1e2 10 1 3\n1e4 10 1\n' 'line 1 : three columns'
mbt '1O2 10 1\n1e4 10 1\n' 'line 1 : not a finite'
mbt 'f mu mu\n' 'no data'
mbg 's/^mball = .*/mball = 0 0 0 1 3 table no_such_file.txt/' 'cannot open'
mbg 's/^mball = .*/mball = 0 0 0 1 3 table/'
printf '1e2 10 1\n1e4 10 1\n' > "$WORK/mb_tab.txt"
mbg 's/^title/spice = 1\ntitle/; s/^mball = .*/mball = 0 0 0 1 3 table mb_tab.txt/' 'no dispersion with spice'
# 軸 1 分割の棒 (薄い円板でない)
sed 's/^mball = .*/mrod = 0 0 -0.4 0 0 0.4 1 0 1 12 2 10/' "$SRC/mball.peec" > "$MR"
(cd "$WORK" && "$PEEC" -n 2 mb.peec > mb.out 2>&1) || true
mbw="$mbw$(grep -c 'one axial division only' "$WORK/mb.out" || true) "
if [ -z "$mbbad" ] && [ "$mbw" = '00 10 01 1 0 0 1 1 0 1 ' ]; then
	printf "%-24s -> OK (%d rejected, mesh warnings only when coarse)\n" "mball guard" $n
else
	printf "%-24s -> NG (wrong :%s, warnings %s)\n" "mball guard" "$mbbad" "$mbw" >&2
	status=1
fi

echo "--- HDF5 converter (tools/peec2h5.py)"
# ソルバー本体は依存ゼロなので、変換スクリプトは numpy + h5py がある環境
# でだけ検証する (無ければスキップ : CI の 3 OS には入れない)。
# 専用ディレクトリで実行して他ケースの残骸を拾わないようにし、変換結果が
# 元の CSV と整合すること (S11 が Zin と一致すること) まで確かめる。
H5DIR="$WORK/h5"
mkdir -p "$H5DIR"
cp "$SRC/tdr_resistor.peec" "$H5DIR/"
(cd "$H5DIR" && "$PEEC" -n 1 tdr_resistor.peec > /dev/null)
grep -q "normal end" "$H5DIR/peec.log"
if python3 -c "import numpy, h5py" 2>/dev/null; then
	if python3 "$SRC/../../tools/peec2h5.py" "$H5DIR" -o "$H5DIR/peec.h5" > /dev/null 2>&1 &&
	   python3 - "$H5DIR/peec.h5" <<'PYEOF'
import sys, h5py, numpy as np
with h5py.File(sys.argv[1]) as f:
    for name in ("frequency", "zin", "transient/time", "transient/excitation"):
        assert name in f, "missing dataset: " + name
    z = f["zin"][0]
    s = f["sparam"][:, 0, 0]
    err = np.abs(s - ((z - 50) / (z + 50))).max()
    assert err < 1e-6, "S11 vs Zin mismatch: %g" % err
    t = f["transient/time"][:]
    assert len(t) > 1 and np.all(np.diff(t) > 0), "bad time axis"
PYEOF
	then
		printf "%-24s -> OK (h5 written and consistent with the CSV)\n" "peec2h5 converter"
	else
		printf "%-24s -> NG (conversion or consistency check failed)\n" "peec2h5 converter" >&2
		status=1
	fi
else
	printf "%-24s -> SKIP (numpy/h5py not installed)\n" "peec2h5 converter"
fi

if [ "$status" -ne 0 ]; then
	echo "*** PEEC validation FAILED" >&2
else
	echo "PEEC validation passed"
fi
exit $status
