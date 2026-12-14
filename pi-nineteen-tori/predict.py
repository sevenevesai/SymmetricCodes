"""Propose the local graphs. No floating point error estimates enter the proof."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["BLIS_NUM_THREADS"] = "1"

from math import comb, sqrt
import numpy as np
from forms import N, S, UNIT, chart, check, gauge, system

Q = 1 << 46
POWER = 1 << 80
POINTS = [
    [23276, -27242, 38453, 28730, 30791, 32826, -44331, 14433, 31951, 34524],
    [35129, -21142, 36954, 24242, 45468, -17822, -2565, 27681, -39661, -40433],
    [22288, 48624, 31206, -35565, 49349, 31161, 38652],
]


def normalize(A):
    raw = np.array(A, float)
    scale = np.max(abs(raw), axis=(1, 2))
    return raw / scale[:, None, None], scale


def inverse(A, den):
    mat = np.array(A.tolist(), float) / den
    scale = np.linalg.norm(mat, axis=1)
    reduced = mat / scale[:, None]
    R = (
        np.linalg.inv(reduced)
        if mat.shape[0] == mat.shape[1]
        else np.linalg.pinv(reduced)
    )
    return [[round(float(v) * POWER) for v in row] for row in R / scale]


def predict(which, pieces):
    q = 2 if which < 2 else 3
    M, mu = normalize(system(q)[0])
    C = M + M.transpose(0, 2, 1)
    rhs = np.zeros(len(M))
    rhs[0] = UNIT / mu[0]
    start = POINTS[which]
    y = np.zeros(len(M))
    for i, c in enumerate(start):
        y[i] = c * S[q * i] / (100000 * sqrt(comb(N, q * i)))
    interp = np.linalg.inv(np.vander(np.linspace(-1.0, 1.0, 5), increasing=True))
    for k in range(4):
        for j in range(pieces):
            values = []
            for h in range(5):
                t = (4 * j + h) / (4 * pieces)
                L = np.array(chart(k, t, q))
                for _ in range(12):
                    x = L @ y
                    f = (M @ x) @ x - rhs
                    if np.linalg.norm(f) < 1.0e-14:
                        break
                    y -= np.linalg.solve((C @ x) @ L, f)
                else:
                    raise ArithmeticError(("predictor failed", which, k, j, h))
                values.append(y.copy())
            poly = interp @ np.array(values)
            yield k, j, [[round(float(v) * Q) for v in row] for row in poly]
        y[gauge(q)[2]] *= 2
    check(all(y[i] > 0 for i in gauge(q)), "initial chart")
