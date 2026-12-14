"""Physical controls. Construct coupled columns from polynomials without the 6j formula."""

from functools import cache
from math import comb, sqrt
from pathlib import Path
import sys
from time import perf_counter
import search_three as three
import search_four as four
import upper
import numpy as np
from spin import check


def binom(a, b):
    return comb(a, b) if b >= 0 else 0


@cache
def cg(m, n, k):
    check((m + n - k) % 2 == 0 and abs(m - n) <= k <= m + n, "triangle")
    p = (m + n - k) // 2
    norm = sqrt(
        sum(comb(p, i) ** 2 / (comb(m, i) * comb(n, p - i)) for i in range(p + 1))
    )
    # highest power of the alternating determinant times the polarized monomial
    C = np.zeros((m + 1, n + 1))
    for i in range(m + 1):
        for j in range(max(0, p - i), min(p + k - i, n) + 1):
            w = i + j - p
            z = sum(
                (-1) ** h * comb(p, h) * binom(m - p, i - h) * binom(n - p, w - i + h)
                for h in range(max(0, p - j, i - m + p), min(p, i, n - j) + 1)
            )
            C[i, j] = z / (sqrt(comb(m, i) * comb(n, j) * comb(k, w)) * norm)
    return C


def couple(a, b, k, m):
    C = cg(a, b, k)
    i, j = np.indices((a + 1, b + 1))
    w = (i + j - (a + b - k) // 2).ravel()
    out = (m * C).ravel()
    return (
        np.bincount(w[w >= 0], weights=out.real[w >= 0], minlength=k + 1)[: k + 1]
        + 1j
        * np.bincount(w[w >= 0], weights=out.imag[w >= 0], minlength=k + 1)[: k + 1]
    )


def words(d):
    if d == 6:
        F, G, _, _ = upper.columns()
        t = max(np.roots([5155568, -355520, -29575]))
        u = (41228 * t - 7375) / 27287040
        v = 13 * (270556 * t + 27805) / 25578216407040
        arg = np.array([1, t, u + 1j * sqrt(v - u * u)])

        def dicke(mat):
            a = mat @ arg * np.sqrt([comb(28, i) for i in range(29)])
            return a / np.linalg.norm(a)

        return 28, dicke(F), dicke(G)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pi-distance"))
    import verify

    d, seeds, x, r = verify.records([d])[0]
    frame = list(zip(*verify.columns(d, seeds)))
    n = verify.length(d)
    f, g = verify.words(frame, x)

    def unit(p):
        a = np.array(
            [sqrt(comb(n, i)) * complex(*item) for i, item in enumerate(zip(*p))]
        )
        return a / np.linalg.norm(a)

    return n, unit(f), unit(g)


def physical(d):
    n, f, g = words(d)
    # The unnormalized pairing has no sign ambiguity.
    phi = (np.outer(f, g) - np.outer(g, f)) / sqrt(2)
    J = np.eye(n + 1)[::-1] * (-1.0) ** np.arange(n + 1)
    chi = J @ phi.conj() @ J.T
    z = []
    y = []
    kl = []
    blocks, edges, U, T = four.prep(n, d)
    C = np.zeros(((n + 1) ** 2, (n + 1) ** 2))
    i, j = np.indices((n + 1, n + 1))
    for a in range(n + 1):
        s = cg(n, n, 2 * a)
        flat = np.flatnonzero(s.ravel())
        C[flat, a * a + (i + j - (n - a)).ravel()[flat]] = s.ravel()[flat]
    check(np.linalg.norm(C.T @ C - np.eye(len(C))) < 1.0e-10, "coupled basis")
    R = C.T @ np.kron(phi, phi) @ C
    u = C.T @ phi.ravel()
    v = C.T @ chi.ravel()

    def amp(w, a):
        return w[a * a : (a + 1) ** 2]

    def cross(a, b):
        return R[a * a : (a + 1) ** 2, b * b : (b + 1) ** 2]

    errors = []
    for k, ng, ps, B, P, Q, F in blocks:

        def twirl(w):
            return np.stack(
                [
                    couple(2 * a, 2 * b, 2 * k, np.outer(amp(u, a), amp(w, b)))
                    for a, b in ng
                ]
            )

        x = twirl(u)
        yy = twirl(v)
        xy = np.stack([couple(2 * a, 2 * b, 2 * k, cross(a, b)) for a, b in ps])
        errors.extend(
            [
                np.linalg.norm(x - Q @ Q.T @ x),
                np.linalg.norm(xy - sqrt(0.75) * F @ Q.T @ x),
            ]
        )
        z.extend((x @ x.conj().T).real.ravel() / sqrt(2 * k + 1))
        y.extend((yy @ yy.conj().T).real.ravel() / sqrt(2 * k + 1))
        kl.extend((xy @ x.conj().T).real.ravel() / sqrt(2 * k + 1))
    errors.append(np.linalg.norm(T @ z - y))
    Z = U @ kl
    p = 0
    res = []
    for ell, pp, ops, W, change in edges:
        r = len(pp)
        res.extend((Z[p : p + r * r].reshape(r, r) @ W).ravel())
        p += r * r
    errors.append(np.linalg.norm(res))
    print(f"four-copy n={n}, d={d}, maximum residual {max(errors):.3g}", flush=True)
    check(max(errors) < 1.0e-9, "lifted equations")


def cg_array(m, n, k):
    C = cg(m, n, k)
    i, j = np.nonzero(C)
    U = np.zeros((m + 1, n + 1, k + 1))
    U[i, j, i + j - (m + n - k) // 2] = C[i, j]
    return U


def check_three(n, d, f, g):
    _, _, W, A, Y = three.setup(n, d - 1)
    Q = np.array([f, g])
    P = Q.T @ Q
    J = np.eye(n + 1)[::-1] * (-1.0) ** np.arange(n + 1)
    omega = np.kron(np.kron(P, P), P)
    gamma = np.kron(np.kron(P, P), J @ P @ J.T)
    z = []
    y = []
    for k, lab in three.parts(n):
        U = np.stack(
            [
                np.einsum("ijt,tlm->ijlm", cg_array(n, n, 2 * a), cg_array(2 * a, n, k))
                for a in lab
            ]
        )
        R = np.einsum("aijl,bilj->ab", U[:, :, :, :, 0], U[:, :, :, :, 0])
        check(np.max(abs(R - three.swap(n, k, lab))) < 1e-10, "middle swap")
        V = U.reshape(len(lab), -1, k + 1)

        def twirl(L):
            raw = np.einsum("ait,ij,bjt->ab", V, L, V, optimize=True)
            return raw / sqrt(k + 1)

        z.extend(twirl(omega).ravel())
        G = twirl(gamma)
        for sign in [1, -1]:
            ids = [i for i, a in enumerate(lab) if (-1) ** (n - a) == sign]
            for p, i in enumerate(ids):
                for j in ids[p:]:
                    y.append(G[i, j] * (sqrt(2) if i != j else 1))
    check(np.linalg.norm(np.array(z) - W @ (W.T @ z)) < 1e-10, "sector")
    check(np.linalg.norm(np.array(y) - Y @ z) < 1e-10, "partial reversal")
    return np.linalg.norm(A @ (W.T @ z))


def controls():
    f = np.array([sqrt(0.3), 0, 0, 0, 0, sqrt(0.7), 0, 0])
    g = np.array([0, 0, sqrt(0.7), 0, 0, 0, 0, -sqrt(0.3)])
    r = check_three(7, 3, f, g)
    g[-1] *= -1
    s = check_three(7, 3, f, g)
    t = check_three(4, 2, [sqrt(0.5), 0, 0, 0, sqrt(0.5)], [0, 0, 1, 0, 0])
    print(f"three-copy n=4 {t:.3g}, n=7 {r:.3g}, wrong sign {s:.3g}", flush=True)
    check(max(r, t) < 1e-10 and s > 1e-3, "positive and negative controls")
    for d in [2, 3, 4, 5, 6]:
        cg.cache_clear()
        physical(d)


if __name__ == "__main__":
    start = perf_counter()
    controls()
    print(f"PASS physical controls, {perf_counter() - start:.3f}s")
