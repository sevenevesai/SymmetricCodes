"""Replay the PI code certificates in integer arithmetic. See paper/main.tex for the proof."""

from functools import cache
from math import comb
from pathlib import Path
import sys
from time import perf_counter


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def length(d):
    check(d >= 2, "distance must be at least two")
    return (3 * d * d + 4) // 4


def multiplicity(d):
    return d * d // 8 + 1 if d % 2 else d * d // 16 + 1


def krawtchouk(n, j, weights):
    """Coefficients of (1-x)^j (1+x)^(n-j), converted by binomial reciprocity."""
    b = weights[j]
    prev, now = 0, 1
    for i in range(n + 1):
        yield (b * now) // weights[i]
        prev, now = now, ((n - 2 * j) * now - (n - i + 1) * prev) // (i + 1)


def shift(n, j):
    return n // 2 - (comb(n, j).bit_length() - 1) // 2


def columns(d, seeds):
    """Columns f_j and g_j in the per-string convention. For n even use g_j / sqrt(3)."""
    n = length(d)
    h = n // 2
    weights = [comb(n, i) for i in range(n + 1)]
    for j in seeds:
        check(0 <= j <= n, "index out of range")
        q = shift(n, j)
        if n % 2:
            check((j - h) % 2 == 0 and (d % 2 or j % 4 == 0), "wrong parity")
            s = (-1) ** ((j + h) // 2)
            f = [
                s * x << (1 + q) if (i - j) % 4 == 0 else 0
                for i, x in enumerate(krawtchouk(n, j, weights))
            ]
            f[j] += 1 << (h + q)
            yield f, f[::-1]
        else:
            check(j % 4 == 2 and j <= h, "wrong even-length seed")
            v = [x << (q + int(j != h)) for x in krawtchouk(n, j, weights)]
            f = [-v[i] if i % 4 == 2 else 0 for i in range(n + 1)]
            for i in {j, n - j}:
                f[i] += 1 << (h + q)
            yield f, [3 * v[i] if i % 4 == 0 else 0 for i in range(n + 1)]


def rows(d):
    """A single logical observable. Reflection, adjoint and support remove duplicates."""
    t = d - 1
    for a in range((t + 1) // 2):
        for b in range(a + (2 if d % 4 == 2 else 0), t - a, 2 if d % 2 else 4):
            yield a, b


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def apply(columns, x):
    return [dot(row, x) for row in zip(*columns)]


def words(frame, x):
    m = len(frame[0])
    parts = [x[:m]]
    if m < len(x):
        parts.append([0] + x[m:])
    return [[apply(c, part) for part in parts] for c in frame]


def contraction_bound(frame, dim):
    # Weighted squared Frobenius norms, summed over the two maps.
    n = len(frame[0][0]) - 1
    weights = [comb(n, i) for i in range(n + 1)]
    return (
        4
        * dim
        * sum(
            dot(weights, [v * v for v in column]) for cols in frame for column in cols
        )
    )


def gradients(d, frame, x):
    """Jacobian in homogeneous coordinates. Include the frozen first coordinate."""
    n = len(frame[0][0]) - 1
    t = d - 1
    wave = words(frame, x)
    weights = [comb(n - t, i) for i in range(n - t + 1)]

    # Each column is supported on one residue class modulo four.
    def compact(col):
        residues = {i % 4 for i, v in enumerate(col) if v}
        check(len(residues) <= 1, "column support")
        start = next(iter(residues), 0)
        return start, col[start::4]

    sparse = [[compact(col) for col in cols] for cols in frame]

    @cache
    def weighted(j, b):
        return [[u * v for u, v in zip(weights, part[b:])] for part in wave[j]]

    def pull(i, a, j, b):
        # C_i[a:]^T diag(weights) (C_j z)[b:], with zero positions omitted.
        result = []
        for vec in weighted(j, b):
            pieces = [vec[h::4] for h in range(4)]
            result.append(
                [
                    dot(col[(a + 3 - start) // 4 :], pieces[(start - a) % 4])
                    for start, col in sparse[i]
                ]
            )
        return result

    def grad(i, a, j, b):
        left = pull(i, a, j, b)
        right = pull(j, b, i, a)
        re = [u + v for u, v in zip(left[0], right[0])]
        if d % 2:
            return re, []
        re.extend(u + v for u, v in zip(left[1][1:], right[1][1:]))
        im = [u - v for u, v in zip(left[1], right[1])]
        im.extend(v - u for u, v in zip(left[0][1:], right[0][1:]))
        return re, im

    for a, b in rows(d):
        if n % 2:
            rr, ri = grad(0, a, 0, b)
            sr, si = grad(1, a, 1, b)
            yield [u - v for u, v in zip(rr, sr)]
            if d % 2 == 0 and a != b:
                yield [u - v for u, v in zip(ri, si)]
        else:
            # (1-i) L01 + (1+i) L10.
            rr, ri = grad(0, a, 1, b)
            sr, si = grad(1, a, 0, b)
            yield [r + i + s - j for r, i, s, j in zip(rr, ri, sr, si)]
            yield [i - r + j + s for r, i, s, j in zip(rr, ri, sr, si)]


def norm(row):
    return sum(map(abs, row))


def approx_inverse(jac, bits=180):
    """Fixed point elimination. Its accuracy is checked separately by multiplication."""
    k = len(jac)
    e = max(v.bit_length() for row in jac for v in row)
    one = 1 << bits
    a = [
        [(v << bits) >> e for v in row] + [int(i == j) * one for j in range(k)]
        for i, row in enumerate(jac)
    ]
    for i in range(k):
        p = max(range(i, k), key=lambda h: abs(a[h][i]))
        a[p], a[i] = a[i], a[p]
        scale = a[i][i]
        check(scale, "zero pivot")
        a[i] = [(v << bits) // scale for v in a[i]]
        for j, row in enumerate(a):
            if i != j:
                a[j] = [v - ((row[i] * w) >> bits) for v, w in zip(row, a[i])]
    return [row[k:] for row in a], one << e


def residual(j, x):
    # Euler identity for homogeneous quadratics.
    doubled = [dot(row, x) for row in j]
    check(all(v % 2 == 0 for v in doubled), "odd Euler pairing")
    return [v // 2 for v in doubled]


def certify_root(j, x, radius, L):
    jac = [row[1:] for row in j]
    p, den = approx_inverse(jac)
    v = residual(j, x)
    eta = max(abs(dot(row, v)) for row in p)
    error = max(
        norm(
            [dot(row, col) - (den if a == b else 0) for b, col in enumerate(zip(*jac))]
        )
        for a, row in enumerate(p)
    )
    lip = error + 2 * radius * L * max(map(norm, p))
    check(2 * lip < den and 2 * eta < den * radius, "root certificate failed")


def detect(d, frame, x, radius, L):
    """Find a nonzero matrix element at weight d, throughout the certified box."""
    n = len(frame[0][0]) - 1
    D = 1 if n % 2 else 3
    weights = [comb(n - d, w) for w in range(n - d + 1)]
    wave = words(frame, x)
    limit = L * radius * (2 * max(map(abs, x)) + radius)

    def evaluate(i, a, j, b):
        re, im = 0, 0
        for p, left in enumerate(wave[i]):
            for q, right in enumerate(wave[j]):
                y = sum(u * v * w for u, v, w in zip(left[a:], right[b:], weights))
                if p == q:
                    re += y
                else:
                    im += (q - p) * y
        return re, im

    for a in range(d + 1):
        for b in range(d + 1):
            pair = evaluate(0, a, 1, b)
            if max(map(abs, pair)) > limit:
                return
            diff = [
                D * u - v for u, v in zip(evaluate(0, a, 0, b), evaluate(1, a, 1, b))
            ]
            if max(map(abs, diff)) > limit:
                return
    raise ValueError("no distance witness")


def records(args=()):
    """Require the full advertised range, even when verifying only selected distances."""
    found = {}
    for line in (
        Path(__file__).with_name("centres.txt").read_text(encoding="ascii").splitlines()
    ):
        if not line.strip() or line.startswith("#"):
            continue
        d, *items = map(int, line.split())
        m = multiplicity(d)
        check(len(items) == m + (m - 1) * (1 if d % 2 else 2), "wrong record length")
        check(d not in found, "duplicate distance")
        found[d] = (d, items[:m], [1 << 120, *items[m:]], 1 << 12)
    check(list(found) == list(range(2, 41)), "certificate coverage")
    return [found[d] for d in map(int, args)] if args else list(found.values())


def verify(d, seeds, x, radius):
    start = perf_counter()
    n = length(d)
    m = multiplicity(d)
    check(len(seeds) == len(set(seeds)) == m, "wrong or repeated seed weights")
    check(
        x[0] > 0 and radius > 0 and len(x) == (m if d % 2 else 2 * m - 1), "wrong chart"
    )
    frame = list(zip(*columns(d, seeds)))
    L = contraction_bound(frame, len(x))
    j = list(gradients(d, frame, x))
    check(
        len(j) == len(x) - 1 and all(len(row) == len(x) for row in j),
        "Jacobian dimension",
    )
    if j:
        certify_root(j, x, radius, L)
    detect(d, frame, x, radius, L)
    return f"d={d:2d} n={n:4d} k={len(j):3d} time={perf_counter() - start:.3f}s"


if __name__ == "__main__":
    cases = records(sys.argv[1:])
    for case in cases:
        print(verify(*case), flush=True)
    print(f"PASS exact distance in {len(cases)} cases")
