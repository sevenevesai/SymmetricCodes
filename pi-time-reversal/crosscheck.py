"""Floating cross-check of centres.txt by the pi-distance erasure test, without reversal.py.

Usage: python pi-time-reversal/crosscheck.py [d ...]
Words: f and g = Theta f for odd n; for even n the two real words with Theta f = f, Theta g = g,
rebuilt here from the record. Distance >= t+1 iff L_ab(f,f) = L_ab(g,g) and
L_ab(f,g) = L_ab(g,f) = 0 for 0 <= a,b <= t, where
    L_ab(x,y) = sum_h C(n-t,h) conj(x_{h+a}) y_{h+b}.
This covers every rank, so it also tests the claim that even ranks are automatic. Prints the
worst relative defect at t = d-1 (centre accuracy, about 1e-16) and at t = d (order one),
each entry relative to sum_h C(n-t,h) |f_{h+a}| |f_{h+b}|. Exits 1 unless every record has
defect below 1e-14 at t = d-1 and above 0.1 at t = d. Not a proof.
"""
import os
import sys
from math import comb

import mpmath as mp

mp.mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))


def defect(f, g, n, t):
    worst = mp.mpf(0)
    H = range(n - t + 1)
    for a in range(t + 1):
        for b in range(t + 1):
            w = [comb(n - t, h) for h in H]
            ff = mp.fsum(w[h] * mp.conj(f[h + a]) * f[h + b] for h in H)
            gg = mp.fsum(w[h] * mp.conj(g[h + a]) * g[h + b] for h in H)
            fg = mp.fsum(w[h] * mp.conj(f[h + a]) * g[h + b] for h in H)
            gf = mp.fsum(w[h] * mp.conj(g[h + a]) * f[h + b] for h in H)
            scale = mp.fsum(w[h] * abs(f[h + a]) * abs(f[h + b]) for h in H)
            worst = max(worst, abs(ff - gg) / scale, abs(fg) / scale, abs(gf) / scale)
    return worst


def real_word(a, n, sc):
    """Theta-fixed word from real parameters: f_w = a_2w + i a_2w+1 (w < n/2), scaled."""
    f = [mp.mpc(0)] * (n + 1)
    for w in range(n // 2):
        f[w] = mp.mpc(a[2 * w], a[2 * w + 1]) / sc[w]
        f[n - w] = (-1) ** w * mp.conj(f[w])
    f[n // 2] = (mp.mpc(a[n]) if (n // 2) % 2 == 0 else mp.mpc(0, a[n])) / sc[n // 2]
    return f


def main():
    want = set(map(int, sys.argv[1:]))
    with open(os.path.join(HERE, "centres.txt")) as fh:
        lines = [list(map(int, ln.split())) for ln in fh if ln.strip() and not ln.startswith("#")]
    ok = True
    for v in lines:
        d, n, k = v[:3]
        if want and d not in want:
            continue
        Y = v[3 + k:]
        N = n + 1
        sc = [mp.mpf(2) ** (64 + comb(n, w).bit_length() // 2) for w in range(N)]
        if n % 2:
            f = [mp.mpc(Y[w], Y[N + w]) / sc[w] for w in range(N)]
            g = [(-1) ** w * mp.conj(f[n - w]) for w in range(N)]
        else:
            f, g = real_word(Y[:N], n, sc), real_word(Y[N:], n, sc)
        norm_f = mp.fsum(comb(n, w) * abs(f[w]) ** 2 for w in range(N))
        overlap = abs(mp.fsum(comb(n, w) * mp.conj(f[w]) * g[w] for w in range(N))) / norm_f
        below, at = defect(f, g, n, d - 1), defect(f, g, n, d)
        ok &= below < mp.mpf('1e-14') and at > mp.mpf('0.1')
        print(f"d={d} n={n}: overlap {mp.nstr(overlap, 2)}, defect at t={d - 1}: "
              f"{mp.nstr(below, 2)}, at t={d}: {mp.nstr(at, 3)}", flush=True)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
