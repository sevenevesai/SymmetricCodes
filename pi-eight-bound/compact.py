"""Symmetry-reduced partial time reversal for numerical discovery."""

from itertools import product
from time import perf_counter
from math import sqrt
from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1] / "pi-six-bound"))
import search_four as sf
from spin import check, six
from four import mirror
import numpy as np
from scipy.linalg import eigh_tridiagonal


def channels(a, b, c, d):
    return range(max(abs(a - b), abs(c - d)), min(a + b, c + d) + 1)


def recouple(a, b, c, d):
    # ((a b)K,c)d -> (a,(b c)J)d. Use the intermediate Casimir of b,c.
    ks = channels(a, b, c, d)
    js = channels(a, d, c, b)
    size = len(ks)
    check(size == len(js), "channels")
    k = np.arange(ks.start, ks.stop, dtype=float)
    k2 = k * (k + 1)
    A, B, C, D = [x * (x + 1.0) for x in (a, b, c, d)]
    w = B + C + (k2 + B - A) * (D - k2 - C) / (2 * np.maximum(k2, 1.0))
    h = k[1:]
    g = h * h
    off = np.sqrt(
        (g - (a - b) ** 2)
        * ((a + b + 1) ** 2 - g)
        * (g - (c - d) ** 2)
        * ((c + d + 1) ** 2 - g)
        / (4 * g * (4 * g - 1))
    )
    e, Q = eigh_tridiagonal(w, off, check_finite=False, lapack_driver="stev")
    m = np.arange(js.start, js.stop)
    check(np.max(abs(e - m * (m + 1))) < 1e-9, "Casimir")
    # Sign at maximum component, using exact Racah sum.
    i = np.argmax(abs(Q), axis=0)
    z = Q[i, np.arange(size)]
    y = np.array(
        [
            sqrt((2 * ks[p] + 1) * (2 * j + 1))
            * six(2 * a, 2 * b, 2 * ks[p], 2 * c, 2 * d, 2 * j)
            for j, p in zip(js, i)
        ]
    )
    check(np.max(abs(abs(z) - abs(y))) < 1e-10, "sign pivot")
    return (Q * np.sign(z * y)).T


def compare():
    diff = 0
    for a, b, c, d in product(range(7), repeat=4):
        ks = channels(a, b, c, d)
        js = channels(a, d, c, b)
        if not ks:
            continue
        R = recouple(a, b, c, d)
        V = np.array(
            [
                [
                    sqrt((2 * k + 1) * (2 * j + 1))
                    * six(2 * a, 2 * b, 2 * k, 2 * c, 2 * d, 2 * j)
                    for k in ks
                ]
                for j in js
            ]
        )
        diff = max(diff, np.max(abs(R - V)))
    print("compare", diff, flush=True)
    check(diff < 1e-10, "direct comparison")


def ppt(minus, blocks):
    t0 = perf_counter()
    loc = {}
    size = 0
    for k, neg, *_ in blocks:
        loc[k] = {u: (size + i * len(neg), i) for i, u in enumerate(neg)}
        size += len(neg) ** 2

    def offsets(a, b, c, d):
        return [loc[k][a, b][0] + loc[k][c, d][1] for k in channels(a, b, c, d)]

    def orbit(a, b, c, d):
        return {(a, b, c, d), (b, a, d, c), (c, d, a, b), (d, c, b, a)}

    take = np.full(size, -1, np.int32)
    groups = {}
    for q in product(minus, repeat=4):
        if q != mirror(*q) or not channels(*q):
            continue
        a, b, c, d = q
        r = mirror(a, d, c, b)
        if q > r:
            continue
        src = offsets(*q)
        dst = offsets(*r)
        R = recouple(a, b, c, d)
        for e in orbit(*q):
            take[offsets(*e)] = src
        for e in orbit(*r):
            take[offsets(*e)] = dst
        groups.setdefault((len(src), q == r), []).append((src, dst, R))
    check(take.min() >= 0, "coverage")
    matrices = []
    while groups:
        (n, same), g = groups.popitem()
        A, B, F = zip(*g)
        matrices.append(
            (np.array(A, np.int32), np.array(B, np.int32), np.stack(F), same)
        )

    class Compact:
        def __matmul__(self, y):
            v = np.empty_like(y)
            for i, j, F, same in matrices:
                v[j] = np.einsum("mij,mj->mi", F, y[i])
                if not same:
                    v[i] = np.einsum("mij,mi->mj", F, y[j])
            return v[take]

    T = Compact()
    y = np.random.default_rng(42).standard_normal(size)[take]
    check(np.max(abs(T @ (T @ y) - y)) < 1e-9, "PPT involution")
    print(
        "compact PPT",
        size,
        sum(F.size for i, j, F, _ in matrices),
        perf_counter() - t0,
        flush=True,
    )
    return T


def prepare(n, d):
    t0 = perf_counter()
    maps = sf.coupled(n)
    minus, plus, blocks = sf.build(n, maps)
    print("setup", n, d, perf_counter() - t0, flush=True)
    edges, U = sf.kl(n, d - 1, maps, minus, plus, blocks)
    del maps
    r = np.random.default_rng(42).standard_normal(U.shape[0])
    check(np.max(abs(U @ (U.T @ r) - r)) < 1e-9, "detection isometry")
    print("KL", perf_counter() - t0, flush=True)
    T = ppt(minus, blocks)
    print("ready", perf_counter() - t0, flush=True)
    return blocks, edges, U, T


if __name__ == "__main__":
    compare()
