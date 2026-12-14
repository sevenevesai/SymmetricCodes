"""Exact row reduction for the 28-qubit code and its octahedral classification."""

from fractions import Fraction as Q
from math import comb

from spin import check


def columns():
    """Multiply F and G by 64 so all columns are integral."""
    F = [[0] * 3 for _ in range(29)]
    G = [[0] * 3 for _ in range(29)]
    a, b = [0] * 29, [0] * 29
    for i, x, y, z, t in [
        (2, -26, -143, 31977, -2185),
        (6, 1, 0, 3553, -57),
        (10, 0, 1, 425, -9),
        (14, 0, 0, 1089, 7),
    ]:
        F[i] = F[28 - i] = [64 * x, 64 * y, 64 * z]
        a[i] = a[28 - i] = t
    for i, x, y, z, t in [
        (0, 5733, 204204, 7024281, -4095),
        (4, 245, -2068, 31977, 1),
        (8, -43, -148, 969, 1),
        (12, 5, 44, 825, 1),
    ]:
        G[i] = G[28 - i] = [x, y, 64 * z]
        b[i] = b[28 - i] = t
    return F, G, a, b


def action(F, G, a, b):
    # 2^14 times the collective Hadamard matrix in per-string coordinates.
    for i in range(29):
        krow = [
            sum(
                (-1) ** h * comb(i, h) * comb(28 - i, j - h)
                for h in range(min(i, j) + 1)
            )
            for j in range(29)
        ]

        def apply(col):
            return sum(x * y for x, y in zip(krow, col))

        check(apply(a) == 2**14 * a[i] and apply(b) == -(2**14) * b[i], "scalar lines")
        for f, g in zip(zip(*F), zip(*G)):
            check(2 * apply(f) == 2**14 * (g[i] - f[i]), "first reflection")
            check(2 * apply(g) == 2**14 * (3 * f[i] + g[i]), "second reflection")


def reduced(rows):
    """Echelon form with normalized leading ones, indexed by pivot column."""
    pivots = {}
    for row in rows:
        a = list(map(Q, row))
        for i, basis in sorted(pivots.items()):
            a = [u - a[i] * v for u, v in zip(a, basis)]
        if any(a):
            k = next(i for i, x in enumerate(a) if x)
            a = [u / a[k] for u in a]
            pivots = {
                i: [u - b[k] * v for u, v in zip(b, a)] for i, b in pivots.items()
            }
            pivots[k] = a
    return pivots


def form(F, G, t, i, j):
    return [
        sum(comb(28 - t, h) * a[h + i] * b[h + j] for h in range(29 - t))
        for a in zip(*F)
        for b in zip(*G)
    ]


def split(A):
    a, b, c, d, e, f, g, h, i = A
    return [a, b + d, c + g, e, f + h, i], [b - d, c - g, f - h]


def difference(F, G, t, i, j):
    return [3 * x - y for x, y in zip(form(F, F, t, i, j), form(G, G, t, i, j))]


def equations(F, G):
    real, imag = [], []
    for i in range(6):
        for j in range(6):
            for A in [form(F, G, 5, i, j), difference(F, G, 5, i, j)]:
                x, y = split(A)
                real.append(x)
                imag.append(y)
    basis = [
        [116025, 0, 0, -2530528, -4641070720, -4336547353600],
        [0, 255, 0, 292, 1033600, -752460800],
        [0, 0, 42829800, 8021, 708623240, 381265582400],
    ]
    check(reduced(real) == reduced(basis), "real equations")
    check(reduced(imag) == reduced([[1, 0, 0]]), "imaginary equation")
    return basis


def evaluate(row, x, u, v):
    a, b, c, d, e, f = row
    return a + b * x + c * u + d * x * x + e * x * u + f * v


def elimination(basis, F, G):
    # All univariate identities below are checked after clearing denominators.
    # The determinant is cubic, and the reductions have degree at most two.
    for x in map(Q, range(1, 6)):
        a, b, c = [evaluate(row, x, 0, 0) for row in basis]
        p, q, r = [row[2] + x * row[4] for row in basis]
        s, t, w = [row[5] for row in basis]
        det = p * (t * c - w * b) - s * (q * c - r * b) + a * (q * w - r * t)
        poly = 5155568 * x * x - 355520 * x - 29575
        check(det == -3612340712448000 * (143 * x + 35) * poly, "determinant")
        check(
            p * t - q * s != 0
            and (p * t - q * s) / x == basis[0][4] * t - basis[1][4] * s,
            "chart",
        )

    # In the quadratic quotient write u=u0+u1*x and v=v0+v1*x.
    def values(x):
        return (41228 * x - 7375) / 27287040, 13 * (270556 * x + 27805) / 25578216407040

    def zero_mod_poly(f):
        u, v, w = [f(x, *values(x)) for x in map(Q, range(3))]
        leading = (w - 2 * v + u) / 2
        return (
            5155568 * u == -29575 * leading
            and 5155568 * (v - u - leading) == -355520 * leading
        )

    for row in basis:
        check(zero_mod_poly(lambda x, u, v: evaluate(row, x, u, v)), "solution")
    check(
        zero_mod_poly(
            lambda x, u, v: v
            - u * u
            - 3 * (5851573684 * x - 528842225) / 22031370398597120
        ),
        "imaginary square",
    )
    row, _ = split(difference(F, G, 6, 0, 0))
    check(
        zero_mod_poly(
            lambda x, u, v: evaluate(row, x, u, v)
            + 64**2 * 1890 * (25124 * x + 15143) / 2663
        ),
        "next weight",
    )
    x = Q(-35, 143)
    a, b = [evaluate(row, x, 0, 0) for row in basis[:2]]
    p, q = [row[2] + x * row[4] for row in basis[:2]]
    s, t = [row[5] for row in basis[:2]]
    u, v = (b * s - a * t) / (p * t - q * s), (a * q - b * p) / (p * t - q * s)
    check(v - u * u == Q(-11025, 288876150784), "linear factor")


def verify():
    F, G, a, b = columns()
    action(F, G, a, b)

    def ratio(w):
        return Q(
            sum(x * x * comb(24, i) for i, x in enumerate(w)),
            sum(x * x * comb(28, i) for i, x in enumerate(w)),
        )

    check((ratio(a), ratio(b)) == (Q(251, 1260), Q(10237, 49140)), "reducible plane")
    check(
        len(reduced(list(zip(*F)) + [a])) == 4
        and len(reduced(list(zip(*G)) + [b])) == 4,
        "fixed-space decomposition",
    )
    elimination(equations(F, G), F, G)
    print(
        "PASS 28-qubit action, 3 real and 1 imaginary constraint, two solutions, exact distance six"
    )


if __name__ == "__main__":
    verify()
