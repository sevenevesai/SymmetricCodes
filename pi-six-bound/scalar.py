"""Two-copy linear programming with exact post-verification."""

import os
import sys
from pathlib import Path
from time import perf_counter

from spin import scalar, check


def verify(n, d, y):
    # A and H=2B-A are nonnegative. H vanishes below distance.
    rows = sum(scalar(n), [])
    check(len(y) == len(rows), "length")
    check(
        all(coef >= 0 for i, coef in enumerate(y) if not n + 1 <= i < n + 1 + d),
        "negative coefficient",
    )
    check(
        all(sum(x * t for x, t in zip(col, y)) < 0 for col in zip(*rows)),
        "nonnegative slack",
    )


def propose(n, d):
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    import numpy as np
    from scipy.optimize import linprog

    rows = sum(scalar(n), [])
    block = np.array(rows, dtype=float)
    k = n + 1
    data = np.vstack((block, -block[k : k + d]))
    p = linprog(np.ones(2 * k + d), A_ub=data.T, b_ub=-np.ones(k), method="highs-ds")
    if p.success:
        z = p.x[: 2 * k].copy()
        z[k : k + d] -= p.x[2 * k :]
        y = [round(float(t) * (1 << 18)) for t in z]
        verify(n, d, y)
        return y
    check(p.status == 2, p.message)


def verify_range(lines):
    for n, line in zip(range(6, 26), lines, strict=True):
        verify(n, 6, list(map(int, line.split())))


if __name__ == "__main__":
    start = perf_counter()
    if sys.argv[1:] == ["--search"]:
        for n in range(6, 26):
            print(*propose(n, 6))
    else:
        check(len(sys.argv) == 1, "expected no arguments or --search")
        x = Path(__file__).with_name("two.txt").read_text(encoding="ascii")
        verify_range(x.splitlines())
        print(f"PASS n=6..25 d=6 two copies, {perf_counter() - start:.3f}s")
