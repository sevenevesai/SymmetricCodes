"""Independent raw split, complexified derivative and negative controls."""

import argparse
from math import comb
from pathlib import Path
from time import perf_counter

from replay import TARGETS, cases
from validate import refine, RADIUS, validate
from jacobian import require
import numpy as np
from flint import acb, acb_mat, arb, ctx


def amplitudes(d, group, x, U):
    n = len(x) // 4 - 1
    D = 3 if d % 4 == 2 and group in ("T", "O") else 1
    words = []
    for j in range(2):
        a = []
        for i in range(n + 1):
            b = comb(n, i)
            k = i + j * (n + 1)
            # Twice the radius in normalized coordinates covers every scaled error.
            factor = (arb(b) / (D if j else 1)).sqrt() / U
            r = arb(0, 2) / RADIUS
            a.append(acb(x[k] * factor + r, x[k + 2 * (n + 1)] * factor + r))
        words.append(a)
    return words


def raw(V, t, derivative):
    """Treat the bra and ket as independent variables, with no symmetry reduction."""
    m = len(V[0])
    n = m - 1
    C = [[a.conjugate() for a in v] for v in V]
    b = [arb(comb(n, i)).sqrt() for i in range(m)]
    J = []

    def compute(a, r, weights, terms):
        value = acb(0)
        row = [acb(0)] * (4 * m)
        for j, k, sign in terms:
            for i, h in enumerate(weights):
                v = h * sign
                L = C[j][i + a] * v
                value += L * V[k][i + r]
                if derivative:
                    row[k * m + i + r] = L
                    row[(j + 2) * m + i + a] = V[k][i + r] * v
        if derivative:
            J.append(row)
        return value

    if derivative:
        require(2 in compute(0, 0, [arb(1)] * m, [(0, 0, 1), (1, 1, 1)]), "raw norm")
    for a in range(t + 1):
        for r in range(t + 1):
            weights = [comb(n - t, i) / (b[i + a] * b[i + r]) for i in range(m - t)]
            for terms in ([(0, 0, 1), (1, 1, -1)], [(1, 0, 1)], [(0, 1, 1)]):
                if 0 not in compute(a, r, weights, terms):
                    if derivative:
                        raise ValueError(f"raw violation at {a}, {r}, {terms}")
                    return True
    if derivative:
        return J
    return False


def rank(J):
    m = len(J)
    A = np.array([[complex(x) for x in row] for row in J])
    B = np.linalg.pinv(A)
    W = acb_mat(J) * acb_mat(B.tolist())
    for i in range(m):
        W[i, i] -= 1
    require(all(abs(a) * (2 * m) < 1 for a in W.entries()), "raw right inverse")
    return m * max(float(abs(a).upper()) for a in W.entries())


def reject(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise ValueError("altered input passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--file", type=Path, default=Path(__file__).with_name("starts.txt")
    )
    parser.add_argument("distances", nargs="*", type=int)
    parser.add_argument("--all", action="store_true", help="check every enclosure")
    args = parser.parse_args()
    ctx.prec = 128
    start = perf_counter()
    count = 0
    worst = 0.0
    for d, group, seed in cases(
        args.file, args.distances or list(TARGETS), not args.all
    ):
        x, U = refine(d, group, seed)
        V = amplitudes(d, group, x, U)
        J = raw(V, d - 1, True)
        worst = max(worst, rank(J))
        require(raw(V, d, False), "missing next-level witness")
        wrong = [V[0], [a * 2 for a in V[1]]]
        require(raw(wrong, d - 1, False), "wrong normalization")
        reject(validate, d, group, x, 2 * U)
        count += 1
        if not args.all or count % 25 == 0:
            print(
                f"{count} d={d} {group} raw rank {len(J)}, elapsed {perf_counter()-start:.1f} s",
                flush=True,
            )
    print(
        f"PASS {count} raw boxes, {2*count} negative controls, peak defect estimate {worst:.6g}"
    )


if __name__ == "__main__":
    main()
