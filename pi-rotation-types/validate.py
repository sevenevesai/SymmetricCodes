"""Integer proof of existence, uniqueness on the slice, regularity and exact distance."""

import os

# Set these before importing a BLAS backend.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["BLIS_NUM_THREADS"] = "1"

from math import isqrt
import numpy as np
from flint import fmpz_mat

from frames import check_group, divisor, project
from jacobian import evaluate, require, system, value

RADIUS = 1 << 78
LARGE = 1 << 66
SEED = 1 << 27
JAC = 1 << 48
INV = 1 << 32


def approx(J):
    return np.array([[a / b for a in row] for row, b in J])


def refine(d, group, seed):
    """Four Newton corrections. Only the resulting rational centre enters the proof."""
    n = 3 * d * d // 4 + 1
    D = divisor(n, group)
    _, b, steps, _, _ = system(d, D)
    require(len(seed) == 4 * (n + 1), "seed length")
    h = n // 2
    unit = 1 << (120 + h)
    x = [a * (unit << 64) // (SEED * isqrt(w << 128)) for a, w in zip(seed, b * 4)]
    for _ in range(4):
        x, factor = project(n, group, x)
        J, F = evaluate(d, D, x, unit * factor)
        dx = np.linalg.solve(approx(J), [a / b for a, b in F])
        x = [
            v // factor - round(float(t) * (1 << 120)) * step
            for v, t, step in zip(x, dx, steps * 4)
        ]
    x, factor = project(n, group, x)
    return x, unit * factor


def norm(A):
    return max(sum(abs(a) for a in row) for row in A)


def contraction(J, F, H):
    """Infinity norm bounds. Denominators of inverse and rounded Jacobian are fixed."""
    M = len(J)
    inverse = np.linalg.inv(approx(J))
    R = [[round(float(a) * INV) for a in row] for row in inverse]
    B = [[a * JAC // b for a in row] for row, b in J]
    defect = (fmpz_mat(R) * fmpz_mat(B)).tolist()
    for i, row in enumerate(defect):
        row[i] -= INV * JAC
    N = norm(R)
    err = int(norm(defect)) + N * M
    require(2 * (err * LARGE + N * H * JAC) < INV * JAC * LARGE, "derivative norm")
    require(all(2 * N * RADIUS * abs(a) < b * INV for a, b in F), "centre residual")
    return (
        (err * LARGE + N * H * JAC) / (INV * JAC * LARGE),
        max(N * RADIUS * abs(a) / (b * INV) for a, b in F),
    )


def validate(d, group, x, U):
    require(all(type(a) is int for a in [*x, U]) and U > 0, "integer data")
    n = 3 * d * d // 4 + 1
    D = divisor(n, group)
    _, _, _, _, next_level = system(d, D)
    check_group(n, group, x)
    M = len(x)
    require(4 * D * M * LARGE**2 < RADIUS**2, "symmetry radius")
    J, F = evaluate(d, D, x, U)
    H = 8 * D * (n + 1)
    defect, residual = contraction(J, F, H)

    # Every normalized real quadratic row has Hessian norm at most H.
    # An orthonormal frame has coordinate norm at most sqrt(D).
    witness = max(
        abs(value(row, x)) * RADIUS // (s * U**2 * 3 * H) for row, s, _ in next_level
    )
    require(witness > 1, "distance might exceed target")
    return defect, residual, witness
