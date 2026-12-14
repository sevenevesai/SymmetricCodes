"""Symmetry projections for finding centres and separate exact tests on the result."""

from functools import lru_cache
from math import comb

from jacobian import require


def divisor(n, group):
    return 3 if group in ("T", "O") and n % 2 == 0 else 1


def support(n, group):
    q = int(group[1])
    r = 0 if group in ("C2a", "D2a", "D2b") else 2 if q == 4 and not n % 2 else 1
    return q, r


def indices(n, group):
    """Coordinates used to start Newton iteration, before the projection."""
    if group == "I":
        return list(range(4 * (n + 1)))
    h = n // 2
    if group in ("T", "O"):
        start = 2 if not n % 2 and group == "O" else 0
        stop = n if n % 2 else h
        keep = list(range(start, stop + 1, 2 if group == "T" else 4))
    else:
        q, r = support(n, group)
        if group[0] == "C":
            keep = [*range(0, n + 1, q), *range(n + 1 + r, 2 * n + 2, q)]
        elif n % q == 1:
            keep = list(range(0, n + 1, q))
        else:
            stop = h - int(group in ("D2a", "D4a"))
            keep = [*range(0, h + 1, q), *range(n + 1 + r, n + 2 + stop, q)]
    return keep + [i + 2 * (n + 1) for i in keep]


@lru_cache(1)
def kraw(n):
    """Row i consists of coefficients of (1-x)^i (1+x)^(n-i)."""
    return [
        [
            sum(
                (-1) ** a * comb(i, a) * comb(n - i, j - a)
                for a in range(max(j + i - n, 0), min(i, j) + 1)
            )
            for j in range(n + 1)
        ]
        for i in range(n + 1)
    ]


def project(n, group, x):
    """Return integer numerator and factor by which to multiply the denominator.

    The verifier checks the group action directly. These projections only aid search.
    """
    if group == "I":
        return x, 1
    h = n // 2
    m = n + 1

    def axial(f, g):
        q, r = support(n, group)
        f = [t if i % q == 0 else 0 for i, t in enumerate(f)]
        g = [t if i % q == r else 0 for i, t in enumerate(g)]
        if group[0] == "D":
            if n % q == 1:
                g = f[::-1]
            else:
                f[h + 1 :] = f[:h][::-1]
                g[h + 1 :] = g[:h][::-1]
                if group in ("D2a", "D4a"):
                    g[h] = 0
                    g[h + 1 :] = [-t for t in g[:h][::-1]]
        return f + g

    def polyhedron(f):
        K = kraw(n)
        if n % 2:
            js = range(0, m, 2 if group == "T" else 4)
            col = [
                sum(
                    f[j]
                    * (
                        (int(i == j) << h)
                        + (
                            2 * (-1) ** ((j + h) // 2) * K[i][j]
                            if (i - j) % 4 == 0
                            else 0
                        )
                    )
                    for j in js
                )
                for i in range(m)
            ]
            return col + col[::-1]
        js = range(0 if group == "T" else 2, h + 1, 2 if group == "T" else 4)
        a = [0] * m
        b = [0] * m
        for j in js:
            for i in range(0, m, 2):
                v = 2 * f[j] * (1 + int(j != h)) * K[i][j]
                if (i - j) % 4 == 0:
                    a[i] += (2 * f[j] * int(i in (j, n - j)) << h) - v * (-1) ** (
                        1 + j // 2
                    )
                else:
                    b[i] += 3 * v * (-1) ** (1 + j // 2)
        return a + b

    out = []
    for offset in (0, 2 * m):
        f = x[offset : offset + m]
        g = x[offset + m : offset + 2 * m]
        out.extend(polyhedron(f) if group in ("T", "O") else axial(f, g))
    return out, 3 << h if group in ("T", "O") else 1


def check_group(n, group, x):
    """Check that the integer centre is fixed under the combined physical/logical action."""
    m = n + 1
    f, g, u, v = [x[i * m : (i + 1) * m] for i in range(4)]
    if group == "I":
        return
    if group not in ("T", "O"):
        q, r = support(n, group)
        for a, b in ((f, g), (u, v)):
            require(all(i % q == 0 or not t for i, t in enumerate(a)), "first residue")
            require(all(i % q == r or not t for i, t in enumerate(b)), "second residue")
            if group[0] == "D":
                if n % q == 1:
                    require(a == b[::-1], "weight reversal")
                else:
                    s = -1 if group in ("D2a", "D4a") else 1
                    require(
                        a == a[::-1] and b == [s * t for t in b[::-1]], "reversal signs"
                    )
        return

    # Check X, Z and HS using the full Krawtchouk matrix on both columns.
    def hs(a, b):
        phases = [
            (re, im)
            if j % 4 == 0
            else (-im, re)
            if j % 4 == 1
            else (-re, -im)
            if j % 4 == 2
            else (im, -re)
            for j, (re, im) in enumerate(zip(a, b))
        ]
        return [
            [sum(k * t for k, t in zip(row, part)) for row in kraw(n)]
            for part in zip(*phases)
        ]

    A, B = hs(f, u)
    C, E = hs(g, v)
    for a, b in ((f, g), (u, v)):
        if n % 2:
            require(
                n % 4 == 1 and a == b[::-1] and not any(a[1::2]),
                "quaternion generators",
            )
            if group == "O":
                require(not any(a[2::4]), "quarter-turn")
        else:
            require(
                n % 8 == 4
                and a == a[::-1]
                and b == b[::-1]
                and not any(a[1::2] + b[1::2]),
                "Klein generators",
            )
            if group == "O":
                require(not any(a[::4] + b[2::4]), "quarter-turn")
    scale = 1 << (n // 2)
    for i in range(m):
        entries = (A[i], B[i], C[i], E[i])
        if n % 2:
            y = (f[i] + g[i], u[i] + v[i], v[i] - u[i], f[i] - g[i])
            factor = scale * (-1) ** ((n - 1) // 4)
        else:
            y = (f[i] - g[i], u[i] - v[i], 3 * f[i] + g[i], 3 * u[i] + v[i])
            factor = scale // 2
        require(entries == tuple(t * factor for t in y), "threefold rotation")
