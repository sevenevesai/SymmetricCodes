"""Independent coefficient comparisons using raw erasure tests on strings."""

from math import comb, isqrt
from time import perf_counter
from flint import fmpz_mat

from forms import system, S, check
from ambient import system as derivative
from paths import axial


def variables(q, r, real=False, partner=True, sigma=1):
    """Terms are (variable, power of i). Reverse the first column with conjugation."""
    w = range(r, 20, q)
    z = [[] for _ in range(20)]
    for j, k in enumerate(w):
        z[k] = [(j, 0)] if real else [(j, 0), (j + len(w), 1)]
    y = [
        [(j, 2 * (h * partner + int(sigma < 0)) - b) for j, b in row]
        for h, row in enumerate(z[::-1])
    ]
    return z, y


def col(i, j):
    a, b = sorted((i, j))
    return b * (b + 1) // 2 + a


def raw(frame, m, p, variation=None, normal=True):
    """All coefficients from splitting off m sites, with products combined by monomial."""
    length = 40 * p if variation else p * (p + 1) // 2 + int(normal)
    rows = []

    def pair(t, u, v, a, b):
        for h in range(20 - t):
            i, j = a + h, b + h
            c = comb(19 - t, h) * ((1 << 16) // (S[i] * S[j]))
            for k, alpha in u[i]:
                for right, beta in v[j]:
                    ph = (beta - alpha) % 4
                    yield k, right, ph % 2, c * (-1 if ph >= 2 else 1)

    def form(t, a, b, columns, trace=False):
        data = [[0] * length for _ in range(2)]
        if trace and not variation:
            data[0][-1] = -2 * (1 << 16)
        for u, v, sgn in columns:
            if variation:
                for k, right, im, c in pair(t, variation[u], frame[v], a, b):
                    data[im][k * p + right] += sgn * c
                for k, right, im, c in pair(t, frame[u], variation[v], a, b):
                    data[im][right * p + k] += sgn * c
            else:
                for k, right, im, c in pair(t, frame[u], frame[v], a, b):
                    data[im][col(k, right)] += sgn * c
        rows.extend(row for row in data if any(row))

    if normal:
        form(0, 0, 0, [(0, 0, 1), (1, 1, 1)], True)
    for a in range(m + 1):
        for b in range(m + 1):
            form(m, a, b, [(0, 0, 1), (1, 1, -1)])
            form(m, a, b, [(0, 1, 1)])
    return rows


def lift(A, normal=True):
    p = len(A[0])
    rows = []
    for i, T in enumerate(A):
        z = [0] * (p * (p + 1) // 2 + int(normal))
        if i == 0 and normal:
            z[-1] = -(1 << 16)
        for j, t in enumerate(T):
            for k, v in enumerate(t):
                z[col(j, k)] += v
        rows.append(z)
    return rows


def compare(R, M, tag):
    a = fmpz_mat(R).rank()
    b = fmpz_mat(M).rank()
    c = fmpz_mat(R + M).rank()
    check(a == b == c, (tag, a, b, c))
    # Removing a required test must strictly reduce the span.
    check(fmpz_mat(M[1:]).rank() < a, ("missed alteration", tag))
    print(tag, "rank", a, flush=True)
    return 1


def transverse():
    frames = variables(1, 0, partner=False)
    direct = raw(frames, 4, 40)
    expected = system(2)[1]
    even = [i for i in range(40) if i % 2 == 0]
    odd = [j + 1 for j in even]
    rows = []
    for T in expected:
        z = [0] * len(direct[0])
        for a, t in enumerate(T):
            for b, c in enumerate(t):
                z[col(even[a], odd[b])] = c
        rows.append(z)
    # Check that all of these are consequences of the full equations.
    rank = fmpz_mat(direct).rank()
    check(
        fmpz_mat(rows).rank() == 24 and fmpz_mat(direct + rows).rank() == rank == 41,
        "transverse",
    )
    wrong = rows[0].copy()
    wrong[-1] += 1
    check(fmpz_mat(direct + [wrong]).rank() > rank, "bad transverse constant")
    print("transverse 24 of 41 rows")
    return 1


def audit():
    check(
        S == [1 << (isqrt(comb(19, i)).bit_length() - 1) for i in range(20)], "scaling"
    )
    count = transverse()
    for q in (2, 3):
        F = variables(q, 0)
        p = 2 * (19 // q + 1)
        low, _, high = system(q)
        for t in (4, 5):
            count += compare(
                raw(F, t, p),
                lift(low + (high if t == 5 else [])),
                f"order {q} through {t}",
            )
        for plus in (True, False):
            V = variables(1, 0, sigma=1 if plus else -1)
            R = raw(F, 4, p, variation=V)
            J = derivative(q, plus)
            M = fmpz_mat(J.nrows() // 40, 40 * p, J.entries()).tolist()
            count += compare(R, M, f"order {q} sign {plus}")
    for q in range(2, 10):
        for r in range(q):
            p = len(range(r, 20, q))
            if r < (19 - r) % q and p >= 3:
                F = variables(q, r, real=True)
                count += compare(
                    raw(F, 4, p, normal=False),
                    lift(axial(q, r), False),
                    f"axial {q}/{r}",
                )
    check(count == 24, "test count")
    return count


if __name__ == "__main__":
    start = perf_counter()
    print(
        f"PASS {audit()} coefficient comparisons and negative controls in {perf_counter()-start:.3f} s"
    )
