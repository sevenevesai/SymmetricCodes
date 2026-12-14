"""A small stand-alone interval certificate at length 49, in per-string amplitudes."""

from fractions import Fraction
from math import comb

# Real parts (including the frozen first coordinate), then imaginary parts.
CENTER = (
    1000000000000,
    -228870887476,
    400333181136,
    -527658111589,
    820976539992,
    -635919376302,
    -753229419263,
    14211827143,
    -288908854239,
)


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def coefficient(i, j, k):
    if i % 4:
        return 0
    z = sum((-1) ** a * comb(i, a) * comb(49 - i, j - a) for a in range(min(i, j) + 1))
    return (2 * z + (1 << 24) * int(i == j)) << k


def frame():
    seeds = [(20, 2), (36, 6), (28, 2), (24, 2), (16, 4)]
    f = [[coefficient(i, j, k) for j, k in seeds] for i in range(50)]
    return f, f[::-1]


def forms(t):
    """Matrices for twice the real and imaginary parts, in that order."""
    f, g = frame()

    def entry(a, b, same, i, j):
        def row(h):
            if same:
                return f[h + a][i] * f[h + b][j] - g[h + a][i] * g[h + b][j]
            return f[h + a][i] * g[h + b][j]

        return sum(comb(49 - t, h) * row(h) for h in range(50 - t))

    for a in range(t + 1):
        for b in range(t + 1):
            for same in (False, True):
                P = [[entry(a, b, same, i, j) for j in range(5)] for i in range(5)]
                B = [[x + y for x, y in zip(row, col)] for row, col in zip(P, zip(*P))]
                C = [[x - y for x, y in zip(row, col)] for row, col in zip(P, zip(*P))]
                yield (
                    (a, b, same, 0),
                    [x + [0] * 4 for x in B] + [[0] * 5 + x[1:] for x in B[1:]],
                )
                yield (
                    (a, b, same, 1),
                    [[0] * 5 + x[1:] for x in C]
                    + [[-u for u in x] + [0] * 4 for x in C[1:]],
                )


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def inverse(a):
    rows = [
        [Fraction(x) for x in line] + [Fraction(i == j) for j in range(len(a))]
        for i, line in enumerate(a)
    ]
    for i in range(len(a)):
        k = next(k for k in range(i, len(a)) if rows[k][i])
        rows[k], rows[i] = rows[i], rows[k]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for k, r in enumerate(rows):
            if k != i:
                rows[k] = [x - r[i] * y for x, y in zip(r, rows[i])]
    return [row[len(a) :] for row in rows]


def verify():
    all_rows = dict(forms(7))
    chosen = [
        all_rows[a, b, True, k]
        for a, b in [(0, 0), (0, 4), (1, 1), (1, 5), (2, 2), (3, 3)]
        for k in range(1 + int(a != b))
    ]

    def jac(M):
        return [2 * dot(row, CENTER) for row in M[1:]]

    p = inverse([jac(M) for M in chosen])
    normalized = [
        [[dot(u, col) for col in zip(*block)] for block in zip(*chosen)] for u in p
    ]
    # The Jacobian of the normalized rows at the center is the identity.
    for i, M in enumerate(normalized):
        check(jac(M) == [int(i == j) for j in range(8)], "inverse")
    for Q in all_rows.values():
        u = jac(Q)
        check(
            Q == [[dot(u, col) for col in zip(*block)] for block in zip(*normalized)],
            "missing equation",
        )

    def value(M):
        return dot(CENTER, [dot(row, CENTER) for row in M])

    def size(M):
        return sum(abs(x) for row in M[1:] for x in row[1:])

    residual = max(abs(value(M)) for M in normalized)
    bound = 2 * max(size(M) for M in normalized)
    R = dict(forms(8))[0, 8, True, 1]
    ratio = Fraction(abs(value(R)), sum(map(abs, jac(R))) + size(R))
    check(residual < Fraction(9, 25) and bound < Fraction(1, 10**10), "contraction")
    check(ratio > 3 * 10**11, "distance")
    print(
        "scaled residual, Lipschitz bound, next-order ratio",
        float(residual),
        float(bound),
        float(ratio),
    )
    print(f"PASS n=49 d=8, {len(all_rows)} real quadratics, rank {len(normalized)}")


if __name__ == "__main__":
    verify()
