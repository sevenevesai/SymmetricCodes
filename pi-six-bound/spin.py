"""Angular momenta in the arguments of six() are doubled, including integer spins."""

from functools import cache
from fractions import Fraction
from math import factorial, isqrt, sqrt


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


@cache
def fact(n):
    return factorial(n)


@cache
def triangle(a, b, c):
    """Delta(a/2,b/2,c/2)^2, returned as numerator and denominator."""
    p, r = divmod(a + b + c, 2)
    if r or min(p - a, p - b, p - c) < 0:
        return 0, 1
    return fact(p - a) * fact(p - b) * fact(p - c), fact(p + 1)


def racah(a, b, c, d, e, f):
    """Return sign and numerator/denominator for the squared Wigner 6j symbol."""
    num, den = 1, 1
    for triple in [(a, b, c), (a, e, f), (d, b, f), (d, e, c)]:
        u, v = triangle(*triple)
        if not u:
            return 0, 0, 1
        num *= u
        den *= v
    i, j, k, ell = (
        (a + b + c) // 2,
        (a + e + f) // 2,
        (d + b + f) // 2,
        (d + e + c) // 2,
    )
    p, q, r = (a + b + d + e) // 2, (a + c + d + f) // 2, (b + c + e + f) // 2
    total = 0
    for z in range(max(i, j, k, ell), min(p, q, r) + 1):
        t = (
            fact(z - i)
            * fact(z - j)
            * fact(z - k)
            * fact(z - ell)
            * fact(p - z)
            * fact(q - z)
            * fact(r - z)
        )
        total += (-1) ** z * (fact(z + 1) // t)
    return (total > 0) - (total < 0), num * total * total, den


def six(a, b, c, d, e, f):
    s, u, v = racah(a, b, c, d, e, f)
    return s * sqrt(u / v)


@cache
def crossing(n, a, b):
    s, u, v = racah(n, n, 2 * a, n, n, 2 * b)
    p, q = isqrt(u), isqrt(v)
    check(p * p == u and q * q == v, "nonrational crossing entry")
    return Fraction(s * p, q)


def scalar(n):
    """Rows for A and 2B-A, applied to v_a = Tr(Pi_a P tensor P)."""
    A, H = [], []
    for ell in range(n + 1):
        row = [(2 * ell + 1) * crossing(n, a, ell) for a in range(n + 1)]
        a = [(-1) ** (n - j) * x for j, x in enumerate(row)]
        A.append(a)
        H.append([2 * x - y for x, y in zip(row, a)])
    return A, H
