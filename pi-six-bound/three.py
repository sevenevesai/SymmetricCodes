"""Check three-copy exclusions for symmetric two-dimensional codes."""

from math import isqrt
from pathlib import Path
from time import perf_counter

from spin import check, racah

SCALE = 1 << 100


def factor(dim, a, b, c, d, e, f):
    """Truncate sqrt(dim) times the 6j symbol to a multiple of 1/SCALE."""
    s, p, q = racah(a, b, c, d, e, f)
    return s * isqrt((dim * p * SCALE**2) // q)


def parts(n):
    for k in range(n % 2, 3 * n + 1, 2):
        yield k, range(abs(k - n) // 2, min(n, (n + k) // 2) + 1)


def channels(n, a, b):
    js = range(max(abs(n - 2 * a), abs(n - 2 * b)), min(n + 2 * a, n + 2 * b) + 1, 2)
    ls = range(abs(a - b), min(a + b, n) + 1)
    return js, ls


def positive(A):
    """Sylvester's criterion by fraction-free elimination."""
    # Leading minors prove definiteness only for a symmetric matrix.
    check(
        all(len(x) == len(A) for x in A) and A == [list(x) for x in zip(*A)],
        "symmetry",
    )
    p = 1
    while A:
        z = A[0][0]
        check(z > 0, "minor not positive")
        A = [
            [(z * v - row[0] * w) // p for v, w in zip(row[1:], A[0][1:])]
            for row in A[1:]
        ]
        p = z


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def product(A, B):
    return [[dot(row, col) for col in zip(*B)] for row in A]


def verify(n, d, items):
    check(
        2 <= d <= n <= 48 and all(abs(x) < 1 << 40 for x in items), "certificate range"
    )
    data = iter(items)
    # Detection multipliers in (a,b,ell) order. Only the upper triangle is needed.
    lambdas = {}
    for a in range(n + 1):
        for b in range(a, n + 1):
            js, ls = channels(n, a, b)
            for ell in ls:
                if ell < d:
                    lambdas[ell, a, b] = next(data)
    # Each PPT multiplier commutes with the first swap.
    Y = {}
    for k, lab in parts(n):
        for sign in [1, -1]:
            indices = [a for a in lab if (-1) ** (n - a) == sign]
            for i, a in enumerate(indices):
                for b in indices[i:]:
                    Y[k, a, b] = Y[k, b, a] = next(data)
            positive([[Y[k, a, b] for b in indices] for a in indices])
    check(next(data, None) is None, "trailing integers")

    # K is the detection multiplier after a change of basis. reversed_y is the
    # partial time reversal of Y. Their denominators are SCALE and SCALE^2.
    K, reversed_y = {}, {}
    for a in range(n + 1):
        for b in range(a, n + 1):
            js, ls = channels(n, a, b)
            U = [
                [
                    (-1) ** ((n + k) // 2)
                    * factor((k + 1) * (2 * ell + 1), 2 * a, n, k, n, 2 * b, 2 * ell)
                    for k in js
                ]
                for ell in ls
            ]
            y = [Y.get((k, a, b), 0) for k in js]
            z = [(-1) ** ell * dot(row, y) for row, ell in zip(U, ls)]
            coeff = [lambdas.get((ell, a, b), 0) for ell in ls]
            for k, col in zip(js, zip(*U)):
                K[k, a, b] = dot(col, coeff)
                reversed_y[k, a, b] = reversed_y[k, b, a] = dot(col, z)

    for k, lab in parts(n):
        R = [
            [
                (-1) ** (n + a + b)
                * factor((2 * a + 1) * (2 * b + 1), n, n, 2 * a, n, k, 2 * b)
                for b in lab
            ]
            for a in lab
        ]
        S = [
            [x - int(i == j) * (SCALE // 2) for j, x in enumerate(row)]
            for i, row in enumerate(R)
        ]
        Z = product(S, [[K.get((k, a, b), 0) for b in lab] for a in lab])
        M = [
            [Z[i][j] + Z[j][i] - 2 * reversed_y[k, a, b] for j, b in enumerate(lab)]
            for i, a in enumerate(lab)
        ]
        same = [
            [M[i][j] if (a + b) % 2 == 0 else 0 for j, b in enumerate(lab)]
            for i, a in enumerate(lab)
        ]
        T = product(R, product(same, R))
        plus = [i for i, a in enumerate(lab) if (n - a) % 2 == 0]
        # Twice the symmetrized dual, summed over three cosets, on the + eigenspace.
        # Removing the identity before the test covers all truncation errors.
        positive(
            [
                [
                    M[i][j] * SCALE**2 + 2 * T[i][j] - int(i == j) * SCALE**4
                    for j in plus
                ]
                for i in plus
            ]
        )


if __name__ == "__main__":
    start = perf_counter()
    x = Path(__file__).with_name("three26.txt").read_text(encoding="ascii")
    verify(26, 6, list(map(int, x.split())))
    print(f"PASS n=26 d=6 three copies, {perf_counter() - start:.3f}s")
