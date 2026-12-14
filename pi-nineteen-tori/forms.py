"""Integer equations for real symmetric codes with two logical states on 19 qubits."""

from math import comb

N = 19
UNIT = 1 << 16
S = [1 << ((comb(N, i).bit_length() - 1) // 2) for i in range(N + 1)]


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def specs(m, transverse=False):
    """Signed diagonal, polynomial degree, product without conjugation, imaginary part."""
    for k in range(m + 1):
        for r in range(1, m - k + 1, 2):
            if k % 2 == int(transverse):
                yield k, r, False, False
                if k:
                    yield k, r, False, True
    for k in range(-m, m + 1):
        if k % 2 != int(transverse):
            for r in range(0, m - abs(k) + 1, 2):
                for imag in (False, True):
                    yield k, r, True, imag


def matrix(k, r, pair, imag, transverse):
    """A form on two even vectors or on an even and an odd vector.

    Both parts of a complex coordinate are stored separately, real parts first.
    The second index in the unconjugated product undergoes weight reversal.
    """
    M = [[0] * 20 for _ in range(20)]
    for i in range(max(0, -k), min(N, N - k) + 1):
        j = N - i - k if pair else i + k
        if not transverse and i % 2:
            continue
        a = comb(N - abs(k), min(i, i + k)) * (N - 2 * i - k) ** r
        c = a * (UNIT // (S[i] * S[j]))
        for side in (0, 1):
            other = side ^ imag
            h = i // 2 + 10 * side
            right = j // 2 + 10 * other
            if i % 2:
                h, right = right, h
            # Re or Im of z_i*z_j or conjugate(z_i)*z_j.
            sign = (-1) ** (side * other + side * int(not pair))
            M[h][right] += sign * c
    return M


def third():
    """The words are on classes 0,1 modulo three with signed conjugate reversal."""

    def row(k, r, pair, imag):
        A = [[0] * 14 for _ in range(14)]
        for i in range(0, N + 1, 3):
            j = N - i - k if pair else i + k
            if not 0 <= j <= N:
                continue
            check(j % 3 == 0, "residue")
            c = (
                comb(N - abs(k), min(i, i + k))
                * (N - 2 * i - k) ** r
                * (UNIT // (S[i] * S[j]))
            )
            if pair:
                c *= (-1) ** (i + k)
            for a in range(2):
                b = a ^ imag
                A[i // 3 + 7 * a][j // 3 + 7 * b] = c * (-1) ** (
                    a * b + a * int(not pair)
                )
        return A

    low = [row(0, 0, False, False)]
    high = []
    for pair in (False, True):
        for k in range(-5, 6, 3) if pair else (0, 3):
            for r in range(6 - abs(k)):
                if (r + k) % 2:
                    rows = high if abs(k) + r == 5 else low
                    rows.append(row(k, r, pair, False))
                    if k:
                        rows.append(row(k, r, pair, True))
    check(len(low) == len(high) == 11, "order three")
    return low, [], high


def system(q=2):
    if q == 3:
        return third()
    check(q == 2, "order")
    diag = [matrix(0, 0, False, False, False)]
    diag.extend(matrix(*spec, False) for spec in specs(4))
    off = [matrix(*spec, True) for spec in specs(4, True)]
    high = [matrix(*spec, False) for spec in specs(5) if abs(spec[0]) + spec[1] == 5]
    check((len(diag), len(off), len(high)) == (17, 24, 17), "dimensions")
    return diag, off, high


def gauge(q):
    return (2, 3, 4) if q == 2 else (1, 2, 5)


def chart(quadrant, t, q=2):
    """The first two gauge components are positive real, the last has fixed phase."""
    m = N // q + 1
    L = [[0] * (2 * m - 3) for _ in range(2 * m)]
    for i in range(m):
        L[i][i] = 1
    for k, i in enumerate(j for j in range(m) if j not in gauge(q)):
        L[m + i][m + k] = 1
    a, b = 1 - t * t, 2 * t
    for _ in range(quadrant):
        a, b = -b, a
    index = gauge(q)[2]
    L[index][index] = a
    L[m + index][index] = b
    return L
