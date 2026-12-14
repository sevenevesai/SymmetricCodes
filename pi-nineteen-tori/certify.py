"""Verify the real tori over complete parameter intervals in integer arithmetic."""

import argparse
from collections import namedtuple
from time import perf_counter
from flint import fmpz_mat as Mat

from forms import N, UNIT, check, gauge, system
from predict import POWER, Q, inverse, predict

Arc = namedtuple("Arc", "start end bounds coefficients error")
R = 1 << 14  # reciprocal of the slice radius
WINDING = [
    [-1, 0, 0, 0, 1, 1, 1, 1, 3, 3],
    [-2, -1, 0, 0, 1, 2, 2, 3, 4, 5],
    [0, 0, 0, 0, 0, 1, 1],
]


def eye(n):
    return Mat([[int(i == j) for j in range(n)] for i in range(n)])


def absolute(A):
    return Mat(A.nrows(), A.ncols(), list(map(abs, A.entries())))


def norm(A):
    return int(max(sum(map(abs, row)) for row in A.tolist()))


def total(series):
    return sum(map(absolute, series), Mat(series[0].nrows(), series[0].ncols()))


def product(A, B):
    C = [Mat(A[0].nrows(), B[0].ncols()) for _ in range(len(A) + len(B) - 1)]
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            C[i + j] += a * b
    return C


def linear(T, x):
    return Mat(T.nrows() // x.nrows(), x.nrows(), (T * x).entries())


def matrices(q=2):
    M, T, H = system(q)
    C = Mat(
        [[(a + b) for a, b in zip(row, col)] for A in M for row, col in zip(A, zip(*A))]
    )
    B = Mat([list(col) for A in T for col in zip(*A)]) if T else None
    high = Mat([list(row) for A in H for row in A])
    return C, B, high


def chart_series(k, j, pieces, q=2):
    """Integer numerator of L on s in [-1,1], t=(2j+1+s)/(2*pieces)."""
    u = 2 * j + 1
    v = 2 * pieces
    W = v * v
    m = N // q + 1
    index = gauge(q)[2]
    A = [Mat(2 * m, 2 * m - 3) for _ in range(3)]
    for i in range(m):
        A[0][i, i] = W
    for i, c in enumerate(h for h in range(m) if h not in gauge(q)):
        A[0][m + c, m + i] = W
    for i, (a, b) in enumerate(((W - u * u, 2 * u * v), (-2 * u, 2 * v), (-1, 0))):
        for _ in range(k):
            a, b = -b, a
        A[i][index, index] = a
        A[i][m + index, index] = b
    return A, W


def point(X, s):
    return sum((c * s**j for j, c in enumerate(X)), Mat(X[0].nrows(), 1))


def rank_bound(J, den, variation):
    """Verify a left inverse throughout the slice box with |s|<=1."""
    M = Mat(inverse(J[0], den))
    D = [M * A for A in J]
    D[0] -= eye(M.nrows()) * (den * POWER)
    # variation is scaled separately and includes the radius.
    bound = norm(total(D))
    extra, scale = variation
    error = norm(absolute(M) * extra)
    a = bound * scale + den * error
    b = den * POWER * scale
    return M, a, b


def arc(which, k, j, Y, pieces, ops):
    C, B, H = ops
    q = 2 if which < 2 else 3
    m = N // q + 1
    dim = 2 * m - 3
    L, W = chart_series(k, j, pieces, q)
    X = product(L, [Mat(dim, 1, row) for row in Y])
    den = Q * W
    x = X[0]
    A = [linear(C, v) for v in X]
    J = product(A, L)
    F = product(A, X)
    F[0][0, 0] -= 2 * UNIT * den * den
    absL = total(L)
    size = absL * Mat(dim, 1, [1] * dim)
    jac_change = linear(absolute(C), size) * absL
    inv, da, db = rank_bound(J, den * W, (jac_change, W * W * R))
    check(2 * da < db, ("contraction", which, k, j, da / db))
    eps = norm(total([inv * f for f in F]))
    base = 2 * den * den * POWER
    check(32 * R * eps < base, ("centre", which, k, j, R * eps / base))
    check((1 << 34) * eps < base, "uniform error")
    ta, tb = 0, 1
    if B is not None:
        T = [linear(B, v) for v in X]
        _, ta, tb = rank_bound(T, den, (linear(absolute(B), size), W * R))
        check(ta < tb, ("transverse", which, k, j, ta / tb))

    if pieces == (256 if q == 2 else 128):
        # The three outward bounds reported in the manuscript.
        d, e, t = ((183, 187, 84), (376, 857, 89), (65, 118, 0))[which]
        check(
            1000 * da < d * db and 10**9 * R * eps < e * base and 1000 * ta <= t * tb,
            "table bounds",
        )

    # Coordinate boxes include the whole true arc and the chosen polygon vertices.
    width = total(X[1:]) + Mat(2 * m, 1, [den // R] * (2 * m))
    check(
        all(sum(abs(row[i]) for row in Y[1:]) + Q // R < Y[0][i] for i in gauge(q)),
        "gauge",
    )
    for i in range(m):
        lo = sum(
            max(0, abs(x[index, 0]) - width[index, 0]) ** 2 for index in (i, m + i)
        )
        hi = sum((abs(x[index, 0]) + width[index, 0]) ** 2 for index in (i, m + i))
        check(lo > 0, ("missing weight", which, k, j, i))
        if i == 0 and q == 2:
            check(
                10 * hi < den * den if which == 0 else 100 * lo > 11 * den * den,
                ("separation", which, k, j),
            )
    # A nonzero compression one degree higher certifies exact distance.
    values = linear(H, x) * x
    errors = (
        linear(absolute(H), width) * absolute(x)
        + linear(absolute(H), absolute(x) + width) * width
    )
    check(
        any(abs(v) > e for v, e in zip(values.entries(), errors.entries())),
        "higher order",
    )
    left = point(X, -1)
    if k % 2 == 0 and not j:
        # Conjugating the solution at a real phase stays in this uniqueness box.
        check(
            all(8 * R * abs(left[i, 0]) < den for i in range(m, 2 * m)), "conjugation"
        )
    return Arc(
        left,
        point(X, 1),
        (float(da / db), float(R * eps / base), float(ta / tb)),
        X,
        (eps, base),
    )


def wind(poly, i):
    m = poly[0].nrows() // 2
    pairs = [(p[i, 0], p[i + m, 0]) for p in poly]
    count = 0
    for (x, y), (a, b) in zip(pairs, pairs[1:] + pairs[:1]):
        det = x * b - a * y
        if y <= 0 < b and det > 0:
            count += 1
        if b <= 0 < y and det < 0:
            count -= 1
    return count


def verify(which, pieces):
    check(pieces >= 1 and which in (0, 1, 2), "parameters")
    q = 2 if which < 2 else 3
    ops = matrices(q)
    den = Q * (2 * pieces) ** 2
    arcs = [arc(which, k, j, Y, pieces, ops) for k, j, Y in predict(which, pieces)]
    check(len(arcs) == 4 * pieces, "interval count")
    for a, b in zip(arcs, arcs[1:] + arcs[:1]):
        check(4 * R * norm(a.end - b.start) < den, "endpoint mismatch")
    poly = [a.start for a in arcs]
    winds = [wind(poly, i) for i in range(N // q + 1)]
    check(winds == WINDING[which], ("wrong winding", winds))
    bounds = [max(x) for x in zip(*(a.bounds for a in arcs))]
    print(f"loop {which}, {len(arcs)} intervals, winding {winds}")
    report = "derivative %.6g, scaled residual %.6g" % tuple(bounds[:2])
    if q == 2:
        report += ", transverse %.6g" % bounds[2]
    print(report, flush=True)
    return arcs


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pieces", type=int, default=256)
    args = p.parse_args()
    start = perf_counter()
    for which in range(2):
        verify(which, args.pieces)
    print(f"PASS two tori in {perf_counter()-start:.2f} s")
