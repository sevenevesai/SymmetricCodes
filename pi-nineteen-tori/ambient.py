"""Verify the derivatives on and transverse to time-reversal frames."""

from math import comb
from time import perf_counter

from certify import Mat, Q, absolute, rank_bound, verify
from forms import N, S, UNIT, check


def terms(q, k, r, pair, imag, plus):
    """The real rows in the variation h of (f,Theta f), with second variation +/-Theta h."""
    m = N // q + 1
    D = [[0] * (2 * m) for _ in range(40)]
    for i in range(max(0, -k), min(N, N - k) + 1):
        j = N - i - k if pair else i + k
        u = (
            comb(N - abs(k), min(i, i + k))
            * (N - 2 * i - k) ** r
            * (UNIT // (S[i] * S[j]))
        )
        if pair:
            u *= (-1) ** (i + k)
        for side in range(2):
            other = side ^ imag
            v = u * (-1) ** (side * other + side * int(not pair))
            if j % q == 0:
                D[i + side * 20][j // q + other * m] += v
            if i % q == 0:
                D[j + other * 20][i // q + side * m] += v * (
                    -1 if pair and not plus else 1
                )
    shift = max(0, 36 - max(int(abs(v)).bit_length() for row in D for v in row))
    return [[v << shift for v in row] for row in D]


def system(q, plus):
    rows = []
    if plus:
        rows.extend(terms(q, 0, 0, False, False, True))
    for pair in (False, True):
        for k in range(-4 if pair else 0, 5):
            for r in range(5 - abs(k)):
                if (r + k) % 2 != int(plus):
                    continue
                rows.extend(terms(q, k, r, pair, False, plus))
                if k or pair:
                    rows.extend(terms(q, k, r, pair, True, plus))
    check(len(rows) == 40 * (31 if plus else 45), "matrix size")
    return Mat(rows)


def check_ranks(curve, q, pieces, label=None):
    limits = []
    den = Q * (2 * pieces) ** 2
    for plus in (True, False):
        A = system(q, plus)
        omit = 20 + (4 if q == 2 else 3)

        def select(y):
            J = Mat(A.nrows() // 40, 40, y.entries())
            if plus:
                return J.transpose()
            return Mat([row[:omit] + row[omit + 1 :] for row in J.tolist()])

        error = select(absolute(A) * Mat(A.ncols(), 1, [1] * A.ncols()))
        largest = 0
        for i, a in enumerate(curve):
            J = [select(A * v) for v in a.coefficients]
            _, num, base = rank_bound(J, den, (error, 1 << 32))
            check(num < base, ("rank", q, i, plus, num / base))
            if label is not None:
                threshold = ((130, 78), (193, 382), (109, 41))[label][0 if plus else 1]
                check(1000 * num < threshold * base, "rank table bound")
            largest = max(largest, num / base)
        limits.append(largest)
    print("full ranks 31 and 39, defects %.6g, %.6g" % tuple(limits), flush=True)


if __name__ == "__main__":
    start = perf_counter()
    for b in (0, 1, 2):
        pieces = 256 if b < 2 else 128
        check_ranks(verify(b, pieces), 2 if b < 2 else 3, pieces, b)
    print(
        f"PASS unrestricted rank 70 on three families in {perf_counter()-start:.2f} s"
    )
