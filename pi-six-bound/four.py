"""Check four-copy exclusions for symmetric two-dimensional codes."""

from math import isqrt
from pathlib import Path
from time import perf_counter

from spin import check, racah
from three import parts

SCALE = 1 << 144
PENALTY = 1 << 90


def coefficient(dim, a, b, c, d, e, f):
    """Truncate a recoupling coefficient toward zero, scaled by SCALE."""
    sign, p, q = racah(a, b, c, d, e, f)
    return sign * isqrt(dim * p * SCALE**2 // q)


def pairs(A, B, k):
    return [(a, b) for a in A for b in B if abs(a - b) <= k <= a + b]


def mirror(a, b, c, d):
    return min((a, b, c, d), (b, a, d, c), (c, d, a, b), (d, c, b, a))


def positive(rows, margin):
    """Integer Cholesky with a strict infinity-norm bound on its residual."""
    # The pivots are those of a Cholesky approximation to A-(margin+1) times the identity.
    # Dropping less than one unit per quotient costs less than 2*max(diag L)
    # per entry in precision^2 A - L L^T after the diagonal shift.
    precision = 1 << 80
    n = len(rows)
    check(
        all(len(x) == n for x in rows) and rows == [list(x) for x in zip(*rows)],
        "symmetry",
    )
    L = [[] for row in rows]
    for i in range(n):
        diag = (rows[i][i] - margin - 1) * precision**2 - sum(x * x for x in L[i])
        check(diag > 0, ("Cholesky pivot", n, i, diag))
        z = isqrt(diag)
        check(z and 2 * n * z < precision**2, "Cholesky precision")
        for j in range(i + 1, n):
            val = rows[i][j] * precision**2 - sum(
                a * b for a, b in zip(L[i], L[j], strict=True)
            )
            L[j].append(val // z)
        L[i].append(z)


def read(n, d, data):
    minus = range((n - 1) % 2, n, 2)
    plus = range(n % 2, n + 1, 2)
    check(all(abs(x) < 1 << 40 for x in data), "multiplier too large")
    stream = iter(data)
    KL = {}
    for ell in range(1, 2 * d - 1):
        inputs = [
            (p, q)
            for p, q in pairs(range(d), range(d), ell)
            if p < q or p == q and ell % 2
        ]
        if inputs:
            KL[ell] = {
                u: {v: next(stream) for v in inputs} for u in pairs(plus, minus, ell)
            }
    Y = {}
    for k in range(2 * n - 1):
        neg = pairs(minus, minus, k)
        block = {}
        for i, (a, b) in enumerate(neg):
            for c, e in neg[i:]:
                key = mirror(a, b, c, e)
                if key not in block:
                    block[key] = next(stream)
        positive([[block[mirror(a, b, c, e)] for c, e in neg] for a, b in neg], 0)
        Y[k] = block
    check(next(stream, None) is None, "trailing data")
    return KL, Y


def rotation(n, k, labels, swaps):
    """Four-spin swap via three coupled bases. Denominator SCALE**3."""
    C = {}
    for a, b in labels:
        C[a, b] = {
            r: (-1) ** (a + n + k)
            * coefficient((2 * b + 1) * (r + 1), 2 * a, n, r, n, 2 * k, 2 * b)
            for r in range(
                max(abs(2 * a - n), abs(2 * k - n)), min(2 * a + n, 2 * k + n) + 1, 2
            )
        }

    def rotate(ab, ce):
        a, b = ab
        c, e = ce
        left, right = C[ab], C[ce]
        return sum(x * swaps[r, a, c] * right[r] for r, x in left.items() if r in right)

    return rotate


def detection(n, KL, swaps):
    # For each output (a,c) form a weighted combination of the coupled
    # low-rank inputs (p,q), then expand it on mixed pairs (b,e).
    out = {}
    for ell, tests in KL.items():
        labels = list(tests)
        inputs = list(next(iter(tests.values())))
        R = rotation(n, ell, labels + inputs, swaps)
        for b, e in labels:
            row = [R((b, e), uv) for uv in inputs]
            for (a, c), test in tests.items():
                z = sum(x * y for x, y in zip(row, test.values(), strict=True))
                out.setdefault((a, b, c, e), []).append(
                    (ell, (-1) ** (b + c + ell) * z)
                )
    return out


def reverse_entries(k, neg, Y):
    """Partial time reversal on the second alternating pair. Denominator SCALE."""
    out = {}
    for i, (a, b) in enumerate(neg):
        for c, e in neg[i:]:
            label = mirror(a, b, c, e)
            if label in out:
                continue
            key = mirror(a, e, c, b)
            out[label] = sum(
                coefficient(
                    (2 * k + 1) * (2 * j + 1), 2 * a, 2 * b, 2 * k, 2 * c, 2 * e, 2 * j
                )
                * Y[j][key]
                for j in range(max(abs(a - e), abs(b - c)), min(a + e, b + c) + 1)
            )
    return out


def block(n, k, tests, Y, swaps):
    minus = range((n - 1) % 2, n, 2)
    plus = range(n % 2, n + 1, 2)
    neg = pairs(minus, minus, k)
    pos = pairs(plus, plus, k)
    R = rotation(n, k, neg + pos, swaps)

    # Lambda has denominator SCALE**4. Compute R^T Lambda column products.
    def column(a, b, c, e):
        return (-1) ** k * sum(
            coefficient(
                (2 * k + 1) * (2 * ell + 1), 2 * a, 2 * b, 2 * k, 2 * e, 2 * c, 2 * ell
            )
            * z
            for ell, z in tests.get((a, b, c, e), [])
        )

    cols = [[column(a, b, c, e) for a, b in pos] for c, e in neg]
    B = []
    for u in neg:
        row = [R(v, u) for v in pos]
        B.append([sum(x * y for x, y in zip(row, z)) for z in cols])
    rev = reverse_entries(k, neg, Y)
    # Twice the symmetric part, plus a term vanishing on the Pluecker space.
    D = SCALE**3
    T = []
    for i, (a, b) in enumerate(neg):
        row = []
        for j, (c, e) in enumerate(neg):
            s = B[i][j] + B[j][i] - 2 * rev[mirror(a, b, c, e)] * SCALE**6
            penalty = int(i == j) * D - 2 * R((a, b), (c, e))
            val = (s + PENALTY * penalty * SCALE**4) // (SCALE**7)
            row.append(val)
        T.append(row)
    positive(T, 2 * len(neg))


def verify(n, d, items, progress=True):
    check(2 <= d <= 8 and d <= n <= 48, "size")
    kl, Y = read(n, d, items)
    swaps = {
        (r, a, c): (-1) ** (n + a + c)
        * coefficient((2 * a + 1) * (2 * c + 1), n, n, 2 * a, n, r, 2 * c)
        for r, lab in parts(n)
        for a in lab
        for c in lab
    }
    tests = detection(n, kl, swaps)
    for k in range(2 * n - 1):
        block(n, k, tests, Y, swaps)
        if progress and k % 10 == 0:
            print(f"k={k:2d} passed", flush=True)


if __name__ == "__main__":
    start = perf_counter()
    x = Path(__file__).with_name("four27.txt").read_text(encoding="ascii")
    verify(27, 6, list(map(int, x.split())))
    print(f"PASS n=27 d=6 four copies, {perf_counter() - start:.3f}s")
