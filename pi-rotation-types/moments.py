"""Rigorous ball evaluations on the certified boxes, in normalized Dicke coordinates."""

from functools import lru_cache
from math import comb

from validate import RADIUS
from frames import divisor
from jacobian import require
from flint import acb, acb_mat, arb, arb_mat, ctx


def adj(A):
    return A.conjugate().transpose()


def frame(n, D, x, U):
    m = n + 1
    r = arb(0, 1) / RADIUS
    rows = []
    for i in range(m):
        b = comb(n, i)
        err = r / (1 << ((b.bit_length() - 1) // 2))

        def amplitude(j):
            a = arb(x[i + j * m]) / U + err
            c = arb(x[i + (j + 2) * m]) / U + err
            return acb(a, c) * (arb(b) / (D if j else 1)).sqrt()

        rows.append([amplitude(0), amplitude(1)])
    return acb_mat(rows)


@lru_cache(2)
def spin(n):
    S = [acb_mat(n + 1, n + 1) for _ in range(3)]
    for i in range(n + 1):
        S[2][i, i] = arb(n - 2 * i) / n
        if i:
            a = arb(i * (n - i + 1)).sqrt() / n
            S[0][i - 1, i] = S[0][i, i - 1] = a
            S[1][i - 1, i] = acb(0, -a)
            S[1][i, i - 1] = acb(0, a)
    return S


def moments(V, S):
    B = [s * V for s in S]
    m = arb_mat([[(adj(V) * b).trace().real] for b in B])
    Q = arb_mat([[(adj(a) * b).trace().real for b in B] for a in B])
    return m, Q


def orientation(V, S):
    P = V * adj(V)
    for k in range(1, 7):
        a, b, c = (s * P * s for s in S)
        P = a + b + c
        if k == 4:
            left = P * V
    return (adj(left) * (P * V)).trace().imag


def fingerprint(V):
    # Squared Hilbert--Schmidt norm of the compression of time reversal.
    n = V.nrows() - 1
    J = acb_mat([[(-1) ** i * V[n - i, j] for j in range(2)] for i in range(n + 1)])
    T = V.transpose() * J
    return (adj(T) * T).trace().real


def classify(d, group, x, U):
    """Use only the incidences already checked at the centre and the certified radius."""
    ctx.prec = 128
    n = 3 * d * d // 4 + 1
    V = frame(n, divisor(n, group), x, U)
    S = spin(n)
    m, Q = moments(V, S)
    if group == "I":
        triple = arb_mat(
            [[a[i, 0] for a in (m, Q * m, Q * Q * m)] for i in range(3)]
        ).det()
        require(abs(triple) > 0, "spin vectors might be dependent")
    elif group == "T":
        require(
            abs((adj(S[0] * V) * S[1] * (S[2] * V)).trace().real) > 0, "cubic moment"
        )
    elif group != "O":
        q = int(group[1])
        if group[0] == "D" and q == 2:
            require(
                all(abs(Q[i, i] - Q[j, j]) > 0 for i in range(3) for j in range(i)),
                "repeated eigenvalue",
            )
        else:
            if group[0] == "C":
                require(abs(m[2, 0]) > 0, "zero dipole")
            else:
                require(abs(Q[0, 0] - Q[2, 2]) > 0, "scalar second moment")
            require(
                any(
                    abs(sum(V[i, j] * V[i + q, j].conjugate() for j in range(2))) > 0
                    for i in range(n + 1 - q)
                ),
                "undetected axial period",
            )
    if n % 2 == 0 and group != "I":
        require(abs(orientation(V, S)) > 0, "undetected chirality")
    return fingerprint(V)
