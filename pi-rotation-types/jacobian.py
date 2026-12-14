"""Quadratic erasure tests and a transverse slice in real string coordinates."""

from functools import lru_cache
from math import comb, gcd


def require(ok, message):
    if not ok:
        raise ValueError(message)


def bands(n, count):
    """Integer multiples of binom(n-k,i) times polynomials of successive degrees."""
    for k in range(count):
        m = n - k
        b = [comb(m, i) for i in range(m + 1)]
        w = [comb(i + k, k) * comb(n - i, k) for i in range(m + 1)]
        previous = None
        p = [1] * (m + 1)
        for ell in range(count - k):
            yield k, ell, [a * r for a, r in zip(b, p)]
            if ell + k + 1 == count:
                break
            q = [(2 * i - m) * r for i, r in enumerate(p)]
            if previous is not None:
                ab = sum(t * a * c for t, a, c in zip(w, q, previous))
                bb = sum(t * c * c for t, c in zip(w, previous))
                q = [bb * a - ab * c for a, c in zip(q, previous)]
            g = gcd(*q)
            require(g > 0, "zero polynomial")
            previous, p = p, [r // g for r in q]


@lru_cache(2)
def system(d, D):
    """Real rows for raw columns (f,g), representing (f,g/sqrt(D))."""
    require(d % 2 == 0 and d >= 4 and D in (1, 3), "parameters")
    n = 3 * d * d // 4 + 1
    m = n + 1
    b = [comb(n, i) for i in range(m)]
    exps = [(a.bit_length() - 1) // 2 for a in b]
    steps = [1 << (n // 2 - e) for e in exps]
    diag = [(D, 0, 0), (-1, 1, 1)]
    off = [(1, 0, 1)]
    tests = []
    first = 0
    levels = [[] for _ in range(d + 1)]
    for k, ell, w in bands(n, d + 1):
        levels[k + ell].append((k, ell, w))
    for degree, level in enumerate(levels):
        block = []
        for k, ell, w in level:
            e = max(
                0,
                max(
                    abs(t).bit_length() - exps[i] - exps[i + k] for i, t in enumerate(w)
                ),
            )

            def put(terms, imaginary, target=0):
                # Variable order Re f, Re g, Im f, Im g.
                row = []
                for c, a, r in terms:
                    for part in (0, 1):
                        left = m * (2 * part + a)
                        right = k + m * (2 * (part ^ imaginary) + r)
                        sign = -c if part and imaginary else c
                        row.append((left, right, [sign * t for t in w]))
                block.append((row, 1 << e, target))

            if k + ell == 0:
                put([(D, 0, 0), (1, 1, 1)], 0, 2 * D)
            put(diag, 0)
            put(off, 0)
            put(off, 1)
            if k:
                put(diag, 1)
                put([(1, 1, 0)], 0)
                put([(1, 1, 0)], 1)
        if degree == d:
            first = len(tests)
        tests.extend(block)
    require(
        first == 4 * m - 7 and len(tests) == 1 + 3 * (d + 1) ** 2, "wrong dimensions"
    )
    return n, b, steps, tests[:first], tests[first:]


def value(row, x):
    return sum(c * x[a + i] * x[b + i] for a, b, w in row for i, c in enumerate(w))


def gauge(n, D, x, weights):
    """Metric duals to four logical and three physical infinitesimal rotations."""
    m = n + 1
    f, g, u, v = [x[j * m : (j + 1) * m] for j in range(4)]
    zero = [0] * m

    def times(a, z=-1):
        return [r * z for r in a]

    def ladder(a, sign):
        return [
            (n - i) * r + sign * i * left
            for i, (left, r) in enumerate(zip([0] + a, a[1:] + [0]))
        ]

    def magnetic(a):
        return [(n - 2 * i) * r for i, r in enumerate(a)]

    def emit(a, b, c, e, scale=1):
        row = [
            k * t * w
            for k, part in zip((D, 1, D, 1), (a, b, c, e))
            for t, w in zip(part, weights)
        ]
        return row, scale

    yield emit(times(u), zero, f, zero)
    yield emit(zero, times(v), zero, g)
    yield emit(g, times(f, -D), v, times(u, -D))
    yield emit(times(v), times(u, -D), g, times(f, D))
    for op in (magnetic, lambda a: ladder(a, 1)):
        yield emit(times(op(u)), times(op(v)), op(f), op(g), n)
    yield emit(*(ladder(a, -1) for a in (f, g, u, v)), scale=n)


def evaluate(d, D, x, U):
    """At x/U return exact (Jacobian numerator, denominator) pairs and residuals.

    A Jacobian column varies the string amplitude multiplied by 2**exps[i].
    The last seven rows fix the gauge through the current centre.
    """
    n, b, steps, tests, _ = system(d, D)
    require(len(x) == 4 * (n + 1) and U > 0, "centre dimensions")
    J = []
    residual = []
    h = n // 2
    for row, scale, target in tests:
        jac = [0] * len(x)
        val = 0
        for a, r, w in row:
            for i, t in enumerate(w):
                left = a + i
                j = r + i
                z = t * x[left]
                jac[left] += t * x[j]
                jac[j] += z
                val += z * x[j]
        J.append((jac, scale))
        residual.append((val - target * U**2, scale * U**2))
    for row, scale in gauge(n, D, x, b):
        J.append((row, scale))
        residual.append((0, 1))
    steps = steps * 4
    return [
        ([a * b for a, b in zip(row, steps)], (s * U) << h) for row, s in J
    ], residual
