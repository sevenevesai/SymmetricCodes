"""Certify every record of centres.txt: a time-reversal-invariant code of distance exactly d.

Usage: python -O pi-time-reversal/certify.py [d ...]   (default: all records)
Odd n: Kramers plane span{f, Theta f}; even n: real code span{f, g}; see reversal.py.
Per record, in python-flint ball arithmetic at 512 bits:
  1. exact checks of the integer tensors (reversal.check_tensors) through rank d, and for
     real codes of the time-reversal parity of every basis operator (reversal.real_forms);
  2. the frozen coordinates take their recorded dyadic values; the free ones (as many as
     equations) are refined by simplified Newton from the recorded centre;
  3. Krawczyk test on the box of radius 2^-160 about the refined centre: K(Y) - c inside the
     open box proves a unique zero in the box of the equations below rank d;
  4. some rank-d equation is bounded away from zero on the box (distance is not d+1);
  5. f is nonzero: some coordinate of f is nonzero on the box. For real codes the rank-0
     equations then give g the same norm as f and orthogonal to it.
Prints one PASS line per record and exits 0 only if all pass.
"""
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import flint  # noqa: E402
import numpy as np  # noqa: E402
from flint import arb, arb_mat, fmpq  # noqa: E402

import reversal  # noqa: E402

PREC = 512
RADIUS_EXP = 160
flint.ctx.prec = PREC
HERE = os.path.dirname(os.path.abspath(__file__))


def evaluate(fs, x):
    out = []
    for _, coef, E in fs:
        acc = arb(0)
        for (p, q), c in coef.items():
            acc += c * x[p] * x[q]
        out.append(acc * arb(2) ** -E)
    return out


def jacobian(fs, x, free):
    col = {v: j for j, v in enumerate(free)}
    J = [[arb(0)] * len(free) for _ in fs]
    for i, (_, coef, E) in enumerate(fs):
        row = J[i]
        for (p, q), c in coef.items():
            if p in col:
                row[col[p]] += c * x[q]
            if q in col:
                row[col[q]] += c * x[p]
        sc = arb(2) ** -E
        J[i] = [v * sc for v in row]
    return arb_mat(J)


def certify(d, n, frozen, Y):
    N, r = n + 1, d // 2
    T = reversal.tensors(n, d)
    reversal.check_tensors(n, T, d)
    if n % 2:
        fs, sep_fs = reversal.forms(n, reversal.odd_ranks(d), T), reversal.forms(n, [d], T)
        expected, f_coords = 3 * r * (2 * r + 1), range(2 * N)
    else:
        fs, sep_fs = reversal.real_forms(n, range(d), T), reversal.real_forms(n, [d], T)
        expected, f_coords = (2 * r + 1) * (3 * r - 2) + 2, range(N)
    m = len(fs)
    free = [i for i in range(2 * N) if i not in set(frozen)]
    if d % 2 != n % 2 or m != expected or len(Y) != 2 * N or len(free) != m:
        raise ValueError(f"record d={d} n={n} does not give a square system")
    x = [arb(fmpq(v, 2 ** 64)) for v in Y]
    y0 = np.array(Y, dtype=float) / 2.0 ** 64
    Jf = reversal.FloatSystem(fs, 2 * N).jac(y0)[:, free]
    P = arb_mat(np.linalg.inv(Jf).tolist())  # exact dyadic preconditioner
    target = arb(2) ** -(PREC - 40)
    for _ in range(60):
        F = evaluate(fs, x)
        if max(abs(v).upper() for v in F) < target:
            break
        step = P * arb_mat([[v] for v in F])
        for k, i in enumerate(free):
            x[i] = arb((x[i] - step[k, 0]).mid())
    F = evaluate(fs, x)
    rho = arb(2) ** -RADIUS_EXP
    box = list(x)
    for i in free:
        box[i] = arb(x[i].mid(), rho)
    JY = jacobian(fs, box, free)
    I = arb_mat([[int(a == b) for b in range(m)] for a in range(m)])
    K = (I - P * JY) * arb_mat([[arb(0, rho)] for _ in range(m)]) - P * arb_mat([[v] for v in F])
    kraw = max(abs(K[k, 0]).upper() for k in range(m))
    exists = kraw < rho
    sep = max(abs(v).lower() for v in evaluate(sep_fs, box))
    nonzero = any(box[i] > 0 or box[i] < 0 for i in f_coords)
    ok = bool(exists and sep > 0 and nonzero)
    print(f"d={d} n={n} equations={m} frozen={len(frozen)} |K-c|<={float(kraw):.1e} "
          f"(radius 2^-{RADIUS_EXP}) rank-{d} gap>={float(sep):.3e} "
          f"{'PASS' if ok else 'FAIL'}", flush=True)
    return ok


def records(path):
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                v = list(map(int, line.split()))
                d, n, k = v[:3]
                yield d, n, v[3:3 + k], v[3 + k:]


def main():
    want = set(map(int, sys.argv[1:]))
    ok = True
    for d, n, frozen, Y in records(os.path.join(HERE, "centres.txt")):
        if want and d not in want:
            continue
        t0 = time.time()
        ok &= certify(d, n, frozen, Y)
        print(f"  {time.time() - t0:.0f} s", flush=True)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
