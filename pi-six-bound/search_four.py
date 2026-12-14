"""Generate the four-copy witnesses. The proof checker in four.py needs no numerical libraries."""

from array import array
from itertools import product
import os
import sys
from math import sqrt
from time import perf_counter

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["BLIS_NUM_THREADS"] = "1"

import numpy as np
from scipy import sparse
import spin
import four
import search_three as three


def report(*args, **kwargs):
    print(*args, **kwargs, file=sys.stderr)


def triangle(a, b, c):
    return abs(a - b) <= c <= a + b


def elementary(n, a, b, k, r):
    # exchange coupling of third and fourth spins
    return (
        (-1) ** (a + n + k)
        * sqrt((2 * b + 1) * (r + 1))
        * spin.six(2 * a, n, r, n, 2 * k, 2 * b)
    )


def coupled(n):
    steps = []
    maps = []
    for r, lab in three.parts(n):
        steps.append((r, lab, three.swap(n, r, lab)))
    for k in range(2 * n + 1):
        labels = [
            (a, b) for a, b in product(range(n + 1), repeat=2) if triangle(a, b, k)
        ]
        ix = {p: i for i, p in enumerate(labels)}
        rows = []
        cols = []
        data = []
        V = []
        p = 0
        for r, lab, s in steps:
            if not triangle(r, n, 2 * k):
                continue
            V.append(s)
            for i, a in enumerate(lab):
                for b in range(abs(k - a), min(n, k + a) + 1):
                    rows.append(p + i)
                    cols.append(ix[a, b])
                    data.append(elementary(n, a, b, k, r))
            p += len(lab)
        assert p == len(labels)
        C = sparse.csr_matrix((data, (rows, cols)), shape=(p, p))
        R = (C.T @ sparse.block_diag(V).tocsr() @ C).toarray()
        assert np.max(abs(R @ R - np.eye(p))) < 1.0e-10
        maps.append((ix, R))
    return maps


def parity(lab, k, pm):
    pos = {p: i for i, p in enumerate(lab)}
    B = np.zeros((len(lab), len(lab)))
    r = 0
    for i, (a, b) in enumerate(lab):
        if a < b:
            B[i, r] = 1 / sqrt(2)
            B[pos[b, a], r] = pm * (-1) ** k / sqrt(2)
        elif a == b and pm * (-1) ** k > 0:
            B[i, r] = 1
        else:
            continue
        r += 1
    return B[:, :r]


def build(n, maps):
    minus = list(range((n - 1) % 2, n, 2))
    plus = list(range(n % 2, n + 1, 2))
    blocks = []
    for k, (ix, R) in enumerate(maps):
        neg = [(a, b) for a, b in product(minus, minus) if triangle(a, b, k)]
        pos = [(a, b) for a, b in product(plus, plus) if triangle(a, b, k)]
        if not neg:
            continue
        indices = [ix[p] for p in neg]
        V = R[np.ix_(indices, indices)]
        L = R[np.ix_([ix[p] for p in pos], indices)]
        B = parity(neg, k, 1)
        E = parity(neg, k, -1)
        lam, U = np.linalg.eigh(B.T @ V @ B)
        assert np.allclose((lam + 1) * (lam - 0.5), 0)
        Q = B @ U[:, lam > 0]
        F = L @ Q * sqrt(4.0 / 3)
        assert np.allclose(F.T @ F, np.eye(Q.shape[1]))
        blocks.append((k, neg, pos, B, E, Q, F))
    return minus, plus, blocks


def dual_transform(a, b, c, d, k, ell):
    return (
        (-1) ** (b + c + k + ell)
        * sqrt((2 * ell + 1) * (2 * k + 1))
        * spin.six(2 * a, 2 * b, 2 * k, 2 * d, 2 * c, 2 * ell)
    )


def kl(n, t, maps, minus, plus, blocks):
    edges = []
    for ell in range(1, 2 * t + 1):
        pp = [(a, c) for a, c in product(plus, minus) if triangle(a, c, ell)]
        ops = [
            (p, q)
            for p, q in product(range(t + 1), repeat=2)
            if (p < q or p == q and ell % 2) and triangle(p, q, ell)
        ]
        if not ops or not pp:
            continue
        ix, R = maps[ell]
        E = R[np.ix_([ix[p] for p in pp], [ix[p] for p in ops])]
        W, s, U = np.linalg.svd(E, full_matrices=False)
        keep = s > 1e-8
        edges.append((ell, pp, ops, W[:, keep], U[keep].T / s[keep]))
    nidx = {}
    nz = 0
    for k, ng, ps, B, P, Q, F in blocks:
        nidx[k] = (
            {e: i for i, e in enumerate(ps)},
            {e: i for i, e in enumerate(ng)},
            nz,
        )
        nz += len(ps) * len(ng)
    # factor to orthonormal rows
    ir = array("i", [0])
    jc = array("i")
    data = array("d")
    i = 0
    for ell, pp, ops, W, change in edges:
        for a, c in pp:
            for b, d in pp:
                for k in range(max(abs(a - b), abs(c - d)), min(a + b, c + d) + 1):
                    ip, im, off = nidx[k]
                    j = off + ip[a, b] * len(im) + im[c, d]
                    jc.append(j)
                    data.append(dual_transform(a, b, c, d, k, ell))
                i += 1
                ir.append(len(data))
    rot = sparse.csr_matrix((data, jc, ir), shape=(i, nz))
    report(
        "KL", rot.shape, rot.nnz, sum(len(p) * w.shape[1] for ell, p, o, w, c in edges)
    )
    return edges, rot


def make_ppt(n, minus, blocks):
    # K,a,b -> row/column index
    ixs = {}
    sz = 0
    for k, neg, pos, B, P, Q, F in blocks:
        ixs[k] = {e: (i, len(neg), sz) for i, e in enumerate(neg)}
        sz += len(neg) ** 2

    def loc(k, a, b, c, d):
        v = ixs[k]
        i, m, p = v[a, b]
        return p + i * m + v[c, d][0]

    # CSR pattern for partial time reversal
    sizes = np.zeros(sz, dtype=np.int32)
    for a, b, c, d in product(minus, repeat=4):
        for j in range(max(abs(a - d), abs(c - b)), min(a + d, c + b) + 1):
            sizes[loc(j, a, d, c, b)] = (
                min(a + b, c + d) - max(abs(a - b), abs(c - d)) + 1
            )
    assert sizes.min() > 0
    pointers = np.r_[0, np.cumsum(sizes)].astype(np.int32)
    indices = np.empty(pointers[-1], dtype=np.int32)
    data = np.empty(pointers[-1])
    start = perf_counter()
    for a, b, c, d in product(minus, repeat=4):
        seq = [(a, b, c, d), (b, a, d, c), (c, d, a, b), (d, c, b, a)]
        other = [(w, z, y, x) for w, x, y, z in seq]
        if (a, b, c, d) != min(seq + other):
            continue
        jx = range(max(abs(a - d), abs(c - b)), min(a + d, c + b) + 1)
        if not jx:
            continue
        kx = range(max(abs(a - b), abs(c - d)), min(a + b, c + d) + 1)
        C = np.array(
            [
                [
                    sqrt((2 * k + 1) * (2 * j + 1))
                    * spin.six(2 * a, 2 * b, 2 * k, 2 * c, 2 * d, 2 * j)
                    for k in kx
                ]
                for j in jx
            ]
        )
        for r, quad in enumerate([seq, other]):
            F, keys, cols = (C, jx, kx) if r == 0 else (C.T, kx, jx)
            for w, x, y, z in quad:
                i = np.array([pointers[loc(j, w, z, y, x)] for j in keys])
                xy = i[:, None] + np.arange(len(cols))[None, :]
                indices[xy] = [loc(k, w, x, y, z) for k in cols]
                data[xy] = F
    R = sparse.csr_matrix((data, indices, pointers), shape=(sz, sz))
    report("PPT", R.shape, R.nnz, perf_counter() - start)
    return R


def prep(n, d):
    start = perf_counter()
    maps = coupled(n)
    minus, plus, blocks = build(n, maps)
    report(
        "basis",
        len(blocks),
        sum(b[-2].shape[1] ** 2 for b in blocks),
        perf_counter() - start,
        flush=True,
    )
    edges, U = kl(n, d - 1, maps, minus, plus, blocks)
    T = make_ppt(n, minus, blocks)
    r = np.random.default_rng(42).normal(size=T.shape[0])
    assert np.max(abs(T @ (T @ r) - r)) < 1e-10
    q = np.random.default_rng(3).normal(size=U.shape[0])
    assert np.max(abs(U @ (U.T @ q) - q)) < 1e-10
    return blocks, edges, U, T


def eigproj(Z, margin):
    e, Q = np.linalg.eigh(Z)
    return (Q * np.maximum(e, margin)) @ Q.T


def sym(x):
    return (x + x.T) / 2


class Model:
    def __init__(self, n, d, prepare=prep):
        self.n, self.d = n, d
        self.blocks, self.edges, self.U, self.T = prepare(n, d)
        self.Ut = self.U.T.tocsr()
        m = 0
        p = 0
        self.vars = []
        self.edges2 = []
        for k, ng, ps, B, P, Q, F in self.blocks:
            ny = len(ng)
            nz = len(ng) * len(ps)
            self.vars.append(
                (Q.shape[1], Q, F, slice(m, m + ny * ny), slice(p, p + nz), B, P)
            )
            m += ny * ny
            p += nz
        self.dimY = m
        self.dimZ = p
        i = 0
        for ell, pp, ops, W, change in self.edges:
            self.edges2.append((slice(i, i + len(pp) ** 2), len(pp), W, change))
            i += len(pp) ** 2
        self.identity = np.concatenate(
            [np.eye(len(ng)).ravel() for _, ng, *_ in self.blocks]
        )

    def embed(self, X):
        a = np.empty(self.dimY)
        b = np.empty(self.dimZ)
        for v, (r, Q, F, i, j, B, P) in zip(X, self.vars):
            w = v @ Q.T
            a[i] = (Q @ w).ravel()
            b[j] = (F @ w).ravel()
        return self.T @ a, b

    def adjoint(self, y, z, scale):
        ty = self.T @ y
        return [
            sym(
                Q.T @ ty[i].reshape(len(Q), len(Q)) @ Q
                + scale * F.T @ z[j].reshape(len(F), len(Q)) @ Q
            )
            for r, Q, F, i, j, B, P in self.vars
        ]

    def project_P(self, z, margin):
        y = np.empty_like(z)
        for r, Q, F, i, j, B, P in self.vars:
            Z = sym(z[i].reshape(len(Q), len(Q)))
            y[i] = (
                B @ eigproj(B.T @ Z @ B, margin) @ B.T
                + P @ eigproj(P.T @ Z @ P, margin) @ P.T
            ).ravel()
        return y

    def project_K(self, z):
        y = self.U @ z
        for i, k, W, change in self.edges2:
            Y = y[i].reshape(k, k)
            Y[:] = (Y @ W) @ W.T
        return self.Ut @ y

    def spectrum(self, X, y):
        a = min(np.linalg.eigvalsh(f).min() for f in X if len(f))
        b = min(
            np.linalg.eigvalsh(y[i].reshape(len(Q), len(Q))).min()
            for r, Q, F, i, j, B, P in self.vars
        )
        return a, b

    def check(self):
        rand = np.random.default_rng(42).standard_normal
        X = [sym(rand((r, r))) for r, *_ in self.vars]
        y, z = self.embed(X)
        g = self.adjoint(y, z, 1)
        assert np.allclose(
            np.concatenate([v.ravel() for v in g]),
            2 * np.concatenate([v.ravel() for v in X]),
        )
        yz = self.project_K(z)
        assert np.allclose(self.project_K(yz), yz)
        ysy = self.project_P(y, -1e10)
        assert np.max(abs(ysy - y)) < 1e-10
        t = np.sqrt(sum(np.linalg.norm(v) ** 2 for v in X))
        report("isometry", t, np.linalg.norm(y), np.linalg.norm(z), flush=True)


def norm(X):
    return sqrt(sum(np.sum(x * x) for x in X))


def solve(n, d, iters, scale=1.0, gamma=1.0, alpha=1.75, period=50, prepare=prep):
    m = Model(n, d, prepare)
    m.check()
    start = perf_counter()
    x = [np.eye(r) for r, *_ in m.vars]
    y = m.identity.copy() * gamma
    z = np.zeros(m.dimZ)
    for it in range(iters + 1):
        a = [(u + w) / (2 + scale**2) for u, w in zip(x, m.adjoint(y, z, scale))]
        b, c = m.embed(a)
        c *= scale
        h = [u - w for u, w in zip(x, a)]
        p = y - b
        ell = z - c
        # projections and Douglas-Rachford step
        A = [eigproj(u - w, 1) for u, w in zip(h, a)]
        B = m.project_P(p - b, gamma)
        C = m.project_K(ell - c)
        if it % period == 0 or it == iters:
            # derive a candidate full dual directly
            v = m.adjoint(B, C, scale)
            cert = -max(np.linalg.eigvalsh(w).max() for w in v if len(w))
            dual = m.spectrum(h, p)
            primal = m.spectrum(a, b)
            report(
                it,
                "def",
                round(cert, 8),
                "dual %.6g,%.6g" % dual,
                "primal %.6g,%.6g" % primal,
                "norms %.4g,%.4g %.2fs" % (norm(h), norm(a), perf_counter() - start),
                flush=True,
            )
            if cert > 1e-7:
                return quantize(m, B, C * scale)
        for u, w, r in zip(x, A, h):
            u += alpha * (w - r)
        y += alpha * (B - p)
        z += alpha * (C - ell)
    raise RuntimeError("no separating vector found")


def quantize(m, Y, Z):
    """Undo isometric changes of detector coordinates, then round the raw dual."""
    data = []

    def record(v):
        data.append(round(float(v) * 2**16))

    s = m.U @ Z
    for i, k, W, change in m.edges2:
        r = -(s[i].reshape(k, k) @ W @ change.T) * sqrt(4.0 / 3)
        for v in r.ravel():
            record(v)
    report("detection", len(data), max(map(abs, data)), flush=True)
    for info, blk in zip(m.vars, m.blocks):
        _, Q, F, i, j, _, _ = info
        g = Y[i].reshape(len(Q), len(Q))
        neg = blk[1]
        ix = {}
        for a, (r, t) in enumerate(neg):
            for b, (u, v) in enumerate(neg[a:], a):
                key = four.mirror(r, t, u, v)
                if key not in ix:
                    record(g[a, b])
                    ix[key] = g[a, b]
                else:
                    spin.check(abs(ix[key] - g[a, b]) < 1e-8, "mirror")
    report("total", len(data), max(map(abs, data)), flush=True)
    return data


if __name__ == "__main__":
    start = perf_counter()
    spin.check(
        sys.argv[1:] in ([], ["--control"]), "expected no arguments or --control"
    )
    n, d = (18, 5) if sys.argv[1:] else (27, 6)
    data = solve(n, d, 1200, alpha=1.7)
    report(f"proposed in {perf_counter() - start:.3f}s", flush=True)
    four.verify(n, d, data, progress=False)
    report(f"verified in {perf_counter() - start:.3f}s including search", flush=True)
    for p in range(0, len(data), 16):
        print(*data[p : p + 16])
