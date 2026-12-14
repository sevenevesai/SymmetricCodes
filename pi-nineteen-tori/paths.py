"""Numerical proposals for the projective checks. No path tracking assumptions."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["BLIS_NUM_THREADS"] = "1"

from itertools import product
from math import comb
import numpy as np

from forms import N, S, UNIT, check


def axial(q, r=0):
    """Integer quadrics for f on r modulo q and g equal to its signed reversal."""
    idx = range(r, N + 1, q)

    def row(k, p, cross=False):
        A = [[0] * len(idx) for _ in idx]
        for i in idx:
            j = N - i - k if cross else i + k
            if j not in idx:
                continue
            u = comb(N - abs(k), min(i, i + k)) * (N - 2 * i - k) ** p
            if cross:
                u *= (-1) ** (i + k)
            A[idx.index(i)][idx.index(j)] = u * (UNIT // (S[i] * S[j]))
        return A

    R = [row(k, p) for k in range(0, 5, q) for p in range(5 - k) if (k + p) % 2]
    R += [
        row(k, p, True)
        for k in range(-4, 5)
        if (N - 2 * r - k) % q == 0
        for p in range(5 - abs(k))
        if (k + p) % 2
    ]
    return R


def ortho(A):
    B = (A + A.transpose(0, 2, 1)) / 2
    m, d, _ = B.shape
    dB = B / np.linalg.norm(B, axis=(1, 2))[:, None, None]
    q = np.linalg.qr(dB.reshape(m, -1).T)[0]
    return q.T.reshape(m, d, d)


def systems(A, seed):
    """Rotate x_j^2=x_m^2 by a random unitary, then interpolate to the target."""
    rng = np.random.default_rng(seed)
    m, d, _ = A.shape
    z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    w = np.linalg.qr(z)[0]
    B = np.eye(d)[:, :, None] * np.eye(d)[None, :, :]
    B = ortho(B[:m] - B[m])
    B = w.T @ B @ w
    t = np.array(list(product([1, -1], repeat=m)))
    z = np.column_stack([t, np.ones(len(t))])
    return np.einsum("ni,ij->nj", z, w.conj()) / np.sqrt(d), B, ortho(A).astype(complex)


def vnorm(x):
    return np.linalg.norm(x, axis=1)


def unit(x):
    return x / vnorm(x)[:, None]


def ev(C, x):
    return (x @ C.reshape(-1, len(C[0])).T).reshape(x.shape[0], C.shape[0], C.shape[1])


def vec(a, b):
    return np.einsum("ijk,ik->ij", a, b)


def linear(J, xx, rhs):
    z = np.zeros((len(J), len(xx[0])), complex)
    z[:, :-1] = rhs
    T = np.concatenate([J, xx[:, None, :].conj()], axis=1)
    return np.linalg.solve(T, z[:, :, None])[:, :, 0]


def walk(C, x, A, step):
    """Track in a moving affine chart. End very short steps near multiple roots."""
    D = A - C
    n = len(x)
    t = np.zeros(n)
    h = np.full(n, 0.02)
    for _ in range(2000):
        j = np.where((t < 1) & (h > 1e-10))[0]
        if not len(j):
            break
        Y = x[j]
        s = t[j]
        B = ev(C, Y)
        E = ev(D, Y)
        J = B + s[:, None, None] * E
        tangent = linear(J, Y, -0.5 * vec(E, Y))
        dt = np.minimum(np.minimum(h[j], 1 - s), step / vnorm(tangent))
        r = s + dt
        z = Y + dt[:, None] * tangent

        def newton(y):
            J = ev(C, y) + r[:, None, None] * ev(D, y)
            return linear(J, Y, 0.5 * vec(J, y))

        dy = newton(z)
        init = vnorm(dy)
        z -= dy
        dy = newton(z)
        second = vnorm(dy)
        conv = (second < 0.15 * init + 1e-14) & (init < 0.2 * step)
        for _ in range(3):
            z -= dy
            dy = newton(z)
        z -= dy
        ok = conv & (vnorm(dy) < 1e-9)
        x[j[ok]] = unit(z[ok])
        t[j[ok]] = r[ok]
        h[j] = np.where(
            ok,
            np.minimum(
                np.where(init < 0.05 * step, 1.55, 1.04),
                np.where(second < 0.05 * init, 2, 1),
            )
            * dt,
            0.45 * dt,
        )
    return t, x


def candidates(q, forms):
    step = {2: 0.09, 3: 0.045}[q]
    scale = np.array([S[i] / comb(N, i) ** 0.5 for i in range(0, N + 1, q)])
    A = np.array(forms, float) * scale[None, None, :] * scale[None, :, None]
    x, C, A = systems(A, 1)
    t, x = walk(C, x, A, step)
    simple = [v for v in x[t == 1] if abs(v @ v) < 1 - 1.0e-10]
    clusters = []
    for v in x[t != 1]:
        if not clusters or max(abs(np.array(clusters) @ v.conj())) < 0.9999:
            clusters.append(v)
    check(
        (len(simple), len(clusters)) == {2: (432, 24), 3: (54, 2)}[q],
        "try smaller path steps",
    )
    return [v * scale for v in simple], [v * scale for v in clusters]
