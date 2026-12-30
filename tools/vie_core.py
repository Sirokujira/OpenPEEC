#!/usr/bin/env python3
"""
vie_core.py — 磁性体の芯による自己インダクタンスの増分の独立実装 (ソルバー本体とは無関係。numpy だけを使う)

mcore.peec (E 形) と、空隙 2 mm の C 形の参照値を作る。芯を立方体のセルに分け、セルの中で一様な磁化 M を未知数にして、
セルの中心で (M/χ + N M) = H0 を共役勾配法で解く (N = 一様に磁化した立方体の反磁界の閉形式、畳み込みは FFT)。
H0 は細線のループの Biot-Savart、ΔL = μ0 ΣM・H0 V。表面を分割するソルバーとは、未知数も積分も共通しない。

使い方 : python3 tools/vie_core.py [セル/mm ...]      (既定 4 6 8。8 は 1 ケース 40 秒ほど)
出力の最後の列は、最後の 3 つの分割からの外挿 (誤差 ∝ 分割^-p の p も合わせる)
"""
import itertools
import sys

import numpy as np

MU0 = 4e-7 * np.pi
MM = 1e-3


def demag(n):
    """立方体 (辺 1) の反磁界テンソルの FFT。行 = 場の成分、列 = 磁化の成分"""
    x, y, z = np.meshgrid(*[np.fft.fftfreq(2 * k, 1 / (2 * k)) for k in n], indexing="ij")

    def corners(f, a, b, c):
        s = 0
        for i, j, k in itertools.product((-0.5, 0.5), repeat=3):
            u, v, w = a + i, b + j, c + k
            s = s + np.sign(i * j * k) * f(u, v, w, np.sqrt(u * u + v * v + w * w))
        return np.fft.rfftn(s / (4 * np.pi))

    def diag(a, b, c):
        return corners(lambda u, v, w, r: np.arctan(v * w / (u * r)), a, b, c)

    def off(a, b, c):
        return corners(lambda u, v, w, r: -np.log(w + r), a, b, c)

    xy, xz, yz = off(x, y, z), off(x, z, y), off(y, z, x)
    return [[diag(x, y, z), xy, xz], [xy, diag(y, z, x), yz], [xz, yz, diag(z, x, y)]]


def biot(path, x):
    h = np.zeros_like(x)
    for a, b in zip(path[:-1], path[1:]):
        a, b = np.array(a, float), np.array(b, float)
        t = (b - a) / np.linalg.norm(b - a)
        r1, r2 = x - a, x - b
        c = np.cross(t, r1)
        f = (r1 @ t) / np.linalg.norm(r1, axis=-1) - (r2 @ t) / np.linalg.norm(r2, axis=-1)
        h += c * (f / (c ** 2).sum(-1) / (4 * np.pi))[..., None]
    return h


def delta_l(rects, thick, k, mu, loop):
    """rects = [x0, x1, y0, y1] mm の和集合を z = 0 .. thick mm に押し出した芯、k = セル/mm"""
    n = (max(r[1] for r in rects) * k, max(r[3] for r in rects) * k, thick * k)
    mask = np.zeros(n)
    for x0, x1, y0, y1 in rects:
        mask[x0 * k:x1 * k, y0 * k:y1 * k, :] = 1
    h, chi, big = MM / k, mu - 1, [2 * m for m in n]
    pos = np.stack(np.meshgrid(*[h * (np.arange(m) + 0.5) for m in n], indexing="ij"), -1)
    h0 = biot([[c * MM for c in q] for q in loop], pos) * mask[..., None]
    d = demag(n)

    def apply(m):
        f = [np.fft.rfftn(m[..., i], s=big, axes=(0, 1, 2)) for i in range(3)]
        o = [np.fft.irfftn(sum(d[i][j] * f[j] for j in range(3)), s=big, axes=(0, 1, 2))[:n[0], :n[1], :n[2]] for i in range(3)]
        return (np.stack(o, -1) + m / chi) * mask[..., None]

    m, r = np.zeros_like(h0), h0.copy()
    p, rr = r.copy(), (r * r).sum()
    stop = 1e-12 * rr
    while rr > stop:
        q = apply(p)
        al = rr / (p * q).sum()
        m += al * p
        r -= al * q
        rn = (r * r).sum()
        p = r + (rn / rr) * p
        rr = rn
    return MU0 * (m * h0).sum() * h ** 3


def extrapolate(k, v):
    """v = L - c k^-p を最後の 3 点に合わせた L"""
    k, v = k[-3:], v[-3:]
    ratio = (v[1] - v[0]) / (v[2] - v[1])
    lo, hi = 0.2, 6.0
    for _ in range(60):
        p = 0.5 * (lo + hi)
        q = (k[0] ** -p - k[1] ** -p) / (k[1] ** -p - k[2] ** -p)
        lo, hi = (p, hi) if q < ratio else (lo, p)
    return v[2] + (v[2] - v[1]) * k[2] ** -p / (k[1] ** -p - k[2] ** -p), p


CORES = {
    "C": ([(0, 3, 0, 12), (0, 12, 0, 3), (0, 12, 9, 12), (9, 12, 0, 5), (9, 12, 7, 12)],
          [(6, 6, -5), (6, 6, 8), (-4, 6, 8), (-4, 6, -5), (6, 6, -5)]),
    "E": ([(0, 3, 0, 16), (0, 10, 0, 3), (0, 10, 6, 10), (0, 10, 13, 16)],
          [(6, 4, -2), (6, 12, -2), (6, 12, 5), (6, 4, 5), (6, 4, -2)]),
}


def main():
    ks = [int(a) for a in sys.argv[1:]] or [4, 6, 8]
    for name, (rects, loop) in CORES.items():
        for mu in (10, 1000):
            v = [delta_l(rects, 3, k, mu, loop) for k in ks]
            s = " ".join("%d: %.4e" % kv for kv in zip(ks, v))
            if len(ks) > 2:
                s += "  -> %.4e (p = %.2f)" % extrapolate(ks, v)
            print("%s core  mu_r = %-5g %s" % (name, mu, s), flush=True)


if __name__ == "__main__":
    main()
