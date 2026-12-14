"""Generate the three-copy witness on stdout. Only three.py is needed to verify it."""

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
from three import parts, channels, verify


def swap(n, k, labels):
    return np.array(
        [
            [
                (-1) ** (n + a + b)
                * sqrt((2 * a + 1) * (2 * b + 1))
                * spin.six(n, n, 2 * a, n, k, 2 * b)
                for b in labels
            ]
            for a in labels
        ]
    )


def kl(n, a, b):
    js, ls = channels(n, a, b)
    w = np.array(
        [
            [
                (-1) ** ((n + k) // 2)
                * sqrt((2 * ell + 1) * (k + 1))
                * spin.six(2 * a, n, k, n, 2 * b, 2 * ell)
                for k in js
            ]
            for ell in ls
        ]
    )
    return js, ls, w


def bases(n, k, labels, s):
    signs = np.array([(-1) ** (n - a) for a in labels])
    perm = s * signs
    assert np.linalg.norm(s @ s - np.eye(len(s))) < 1.0e-10
    assert np.linalg.norm(perm @ perm @ perm - np.eye(len(s))) < 1.0e-10
    E = np.eye(len(s))[:, signs == 1]
    if not E.shape[1]:
        return []
    eig, U = np.linalg.eigh(E.T @ s @ E)
    assert np.max(abs((eig + 0.5) * (eig - 1))) < 1.0e-10
    U = E @ U
    X = U[:, eig > 0]
    A = U[:, eig < 0]
    B = (2 * s @ A + A) / sqrt(3)
    return [g for g in [(X,), (A, B)] if g[0].shape[1]]


def lift(basis):
    # Isometric svec basis to S3-invariant blocks, excluding the sign representation.
    n = basis[0].shape[1]
    p, q = np.triu_indices(n)
    r = sum(x[:, p, None] * x.T[q][None, :, :] for x in basis)
    r = (r + r.transpose(2, 1, 0)) * np.where(p == q, 0.5, 1 / sqrt(2))[None, :, None]
    return (r / sqrt(len(basis))).transpose(0, 2, 1).reshape(-1, len(p))


def symmat(n, start):
    p, q = np.triu_indices(n)
    idx = np.zeros((n, n), dtype=int)
    idx[p, q] = idx[q, p] = start + np.arange(len(p))
    return idx, np.where(np.eye(n, dtype=bool), 1.0, 1.0 / sqrt(2.0))


def setup(n, t):
    idx = {}
    idx2 = {}
    labels_kl = []
    groups = []
    groups2 = []
    fig = 0
    ppt_dim = 0
    S = []
    W = []
    for k, lab in parts(n):
        s = swap(n, k, lab)
        p = len(s)
        ids = np.arange(p * p).reshape(p, p) + fig
        for i, a in enumerate(lab):
            for j, b in enumerate(lab):
                idx[k, a, b] = ids[i, j]
        fig += p * p
        # Left multiplication by the swap minus half the identity.
        S.append(sparse.kron(s - 0.5 * np.eye(p), sparse.eye(p), format="csr"))
        basis = bases(n, k, lab, s)
        groups.extend(g[0].shape[1] for g in basis)
        W.append(
            np.column_stack([lift(g) for g in basis]) if basis else np.zeros((p * p, 0))
        )
        for parity in [1, -1]:
            pp = [a for a in lab if (-1) ** (n - a) == parity]
            if not pp:
                continue
            groups2.append(len(pp))
            for i, a in enumerate(pp):
                for j, b in enumerate(pp[i:], i):
                    idx2[k, a, b] = ppt_dim
                    ppt_dim += 1
    W = sparse.block_diag(W).tocsr()
    W.eliminate_zeros()
    S = sparse.block_diag(S).tocsr()
    S.eliminate_zeros()
    kl_cols = []
    kl_rows = []
    kl_data = []
    pcols = []
    prows = []
    pdata = []
    for a in range(n + 1):
        for b in range(a, n + 1):
            js, ls, w = kl(n, a, b)
            cols = [idx[k, a, b] for k in js]
            assert np.linalg.norm(w @ w.T - np.eye(len(js))) < 1.0e-10
            if (a + b) % 2 == 0:
                y = (w.T * np.array([(-1) ** ell for ell in ls])) @ w
                y *= 1 if a == b else sqrt(2)
                for k, vals in zip(js, y):
                    prows.extend([idx2[k, a, b]] * len(js))
                    pcols.extend(cols)
                    pdata.extend(vals)
            for ell, vals in zip(ls, w):
                if ell > t:
                    break
                kl_rows.extend([len(labels_kl)] * len(js))
                kl_cols.extend(cols)
                kl_data.extend(vals)
                labels_kl.append((ell, a, b))
    A = (
        sparse.csr_matrix((kl_data, (kl_rows, kl_cols)), shape=(len(labels_kl), fig))
        @ S
        @ W
    )
    Y = sparse.csr_matrix((pdata, (prows, pcols)), shape=(ppt_dim, fig))
    return groups, groups2, W, A.toarray(), Y


class PSD:
    def __init__(self, blocks):
        self.groups = {}
        off = 0
        for n in blocks:
            idx, _ = symmat(n, off)
            self.groups.setdefault(n, []).append(idx)
            off += n * (n + 1) // 2
        self.length = off
        self.indices = []
        for n, ids in self.groups.items():
            idx = np.stack(ids)
            p, q = np.triu_indices(n)
            self.indices.append(
                (idx, np.where(np.eye(n, dtype=bool), 1.0, 1.0 / sqrt(2.0)), p, q)
            )

    def identity(self):
        z = np.zeros(self.length)
        for idx, w, p, q in self.indices:
            z[idx[:, p[p == q], q[p == q]]] = 1
        return z

    def project(self, x, margin=0.0):
        result = np.empty(self.length)
        for idx, w, p, q in self.indices:
            if len(p) == 1:
                result[idx] = np.maximum(margin, x[idx])
                continue
            ell, Q = np.linalg.eigh(w * x[idx])
            r = (Q * np.maximum(ell, margin)[:, None, :]) @ Q.transpose(0, 2, 1)
            result[idx[:, p, q]] = r[:, p, q] / w[p, q]
        return result

    def minimum(self, x):
        return min(
            np.linalg.eigvalsh(w * x[idx]).min() for idx, w, p, q in self.indices
        )


def solve(n, d, iters=1000):
    """Reflect about the orthogonal complement of the equality subspace and shifted PSD cone."""
    groups, groups2, W, A, Y = setup(n, d - 1)
    rx = np.random.default_rng(42).normal(size=len(A.T))
    spin.check(np.max(abs(rx - W.T @ (Y.T @ (Y @ (W @ rx))))) < 1.0e-9, "PPT isometry")
    U, s, V = np.linalg.svd(A, full_matrices=False)
    keep = s > 1.0e-9
    rowspace = V[keep]
    vec = U[:, keep] / s[keep]
    H = PSD(groups)
    P = PSD(groups2)
    x = H.identity()
    y = P.identity()
    Tleft = Y.T.tocsr()
    Wleft = W.T.tocsr()
    for i in range(iters + 1):
        a = (x + Wleft @ (Tleft @ y)) / 2
        a -= rowspace.T @ (rowspace @ a)
        b = Y @ (W @ a)
        h = x - a
        p = y - b
        if i % 50 == 0:
            k = min(H.minimum(h), P.minimum(p))
            if k > 1.0e-7:
                target = h + Wleft @ (Tleft @ p)
                coeff = vec @ (rowspace @ target)
                spin.check(max(abs(A.T @ coeff - target)) < 1e-8, "detector fit")
                print(f"dual at step {i}, minimum {k:.6g}", file=sys.stderr)
                return coeff, p
        x += 1.75 * (H.project(h - a, 1.0) - h)
        y += 1.75 * (P.project(p - b, 1.0) - p)
    raise RuntimeError("no separating vector found")


def quantize(n, coef, weights):
    rows = [list(coef)]
    p = iter(weights)
    for k, lab in parts(n):
        for sign in [1, -1]:
            labels = [a for a in lab if (-1) ** (n - a) == sign]
            if labels:
                rows.append(
                    [
                        next(p) / (sqrt(2) if a != b else 1.0)
                        for i, a in enumerate(labels)
                        for b in labels[i:]
                    ]
                )
    spin.check(next(p, None) is None, "unused weights")
    return [[round(float(v) * 2**16) for v in row] for row in rows]


if __name__ == "__main__":
    start = perf_counter()
    rows = quantize(26, *solve(26, 6))
    verify(26, 6, sum(rows, []))
    for row in rows:
        print(*row)
    print(f"verified in {perf_counter() - start:.3f}s", file=sys.stderr)
