"""Search for time-reversal-invariant codes of distance d on n qubits; emit a certificate record.

Usage: python pi-time-reversal/search.py d n [--trials T] [--seed S]
       [--mod k a] [--append FILE]
Odd n needs odd d (Kramers planes), even n needs even d (real codes); see reversal.py.
Levenberg-Marquardt from random unit vectors on those equations plus the norm of f.
`--mod k a` (odd n only) restricts f to weights w = a (mod k). The best root is polished by
Newton on a square subsystem and, with --append, written as one line of centres.txt:
    d n k i_1 .. i_k Y_0 .. Y_{2n+1}
where i_j are the frozen coordinates and Y the scaled coordinates in units of 2^-64.
The record is only a proposal; certify.py decides.
"""
import argparse
import os
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

from math import comb, sqrt  # noqa: E402

import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

import reversal  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("d", type=int)
    ap.add_argument("n", type=int)
    ap.add_argument("--trials", type=int, default=20)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--mod", type=int, nargs=2, metavar=("k", "a"))
    ap.add_argument("--append")
    args = ap.parse_args()
    d, n = args.d, args.n
    if d % 2 != n % 2 or (args.mod and n % 2 == 0):
        raise SystemExit("need d and n both odd (Kramers) or both even (real); --mod needs odd n")
    N, r = n + 1, d // 2
    T = reversal.tensors(n, d - 1)
    s = reversal.scales(n)
    if n % 2:
        fs = reversal.forms(n, reversal.odd_ranks(d), T)
        E = 2 * (n - 1) - 3 * r * (2 * r + 1)
        weight = list(range(N)) * 2  # string weight of each coordinate
        wt = np.array([comb(n, w) / 4.0 ** s[w] for w in weight])  # |f|^2 = sum wt y^2
    else:
        fs = reversal.real_forms(n, range(d), T)
        E = 2 * (n - 1) - (2 * r + 1) * (3 * r - 2)
        weight = [min(j // 2, n // 2) for j in range(N)] * 2
        wt = np.array([(1 if j == n else 2) * comb(n, w) / 4.0 ** s[w] if j < N else 0.0
                       for j, w in enumerate(weight)])
    sysf = reversal.FloatSystem(fs, 2 * N)
    support = [w for w in range(N) if args.mod is None or w % args.mod[0] == args.mod[1]]
    cols = np.array(support + [N + w for w in support])

    def full(z):
        y = np.zeros(2 * N)
        y[cols] = z
        return y

    pad = max(0, cols.size - sysf.m - 1)  # MINPACK LM needs at least as many residuals as unknowns

    def res(z):
        y = full(z)
        return np.concatenate([sysf.res(y), [wt @ (y * y) - 1], np.zeros(pad)])

    def jac(z):
        y = full(z)
        return np.vstack([sysf.jac(y), 2 * wt * y, np.zeros((pad, 2 * N))])[:, cols]

    rng = np.random.default_rng(args.seed)
    unscale = np.array([2.0 ** s[w] / sqrt(comb(n, w)) for w in weight])
    ok, best, bz = 0, np.inf, None
    t0 = time.time()
    for _ in range(args.trials):
        z0 = (rng.normal(size=2 * N) * unscale)[cols]
        z0 /= sqrt(wt[cols] @ (z0 * z0))
        sol = least_squares(res, z0, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                            max_nfev=2000)
        rr = np.linalg.norm(sol.fun)
        ok += rr < 1e-13
        if rr < best:
            best, bz = rr, sol.x
    y = full(bz)
    J = sysf.jac(y)
    sv = np.linalg.svd(J, compute_uv=False)
    rank = int((sv > 1e-9 * sv[0]).sum())
    print(f"d={d} n={n} E={E} mod={args.mod} ok={ok}/{args.trials} best={best:.2e} "
          f"rank={rank}/{sysf.m} ({time.time() - t0:.0f}s)", flush=True)
    if best > 1e-13 or rank < sysf.m or not args.append:
        return
    Z = np.linalg.svd(J)[2][sysf.m:]
    frozen = sorted(sla.qr(Z, pivoting=True)[2][: 2 * N - sysf.m].tolist())
    free = [i for i in range(2 * N) if i not in set(frozen)]
    for _ in range(4):
        y[free] -= np.linalg.solve(sysf.jac(y)[:, free], sysf.res(y))
    print(f"frozen {len(frozen)}, square cond {np.linalg.cond(sysf.jac(y)[:, free]):.2e}, "
          f"residual {np.abs(sysf.res(y)).max():.2e}")
    Y = [int(round(v * 2.0 ** 64)) for v in y]
    with open(args.append, "a") as fh:
        fh.write(" ".join(map(str, [d, n, len(frozen)] + frozen + Y)) + "\n")


if __name__ == "__main__":
    main()
