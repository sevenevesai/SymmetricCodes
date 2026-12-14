"""Independent enclosure of the distance-six and distance-eight separators.

Use DLMF 34.5.11 and 34.5.14 instead of the factorial formula. No imports
from either the integer checker or discovery code. All spins passed to
recouple and both of its output indices are doubled.
"""

import lzma
import os
from pathlib import Path
import sys
from time import perf_counter

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["BLIS_NUM_THREADS"] = "1"

import numpy as np
from flint import arb, arb_mat, ctx

EIGHT = Path(__file__).resolve().parent
SIX = EIGHT.parent / "pi-six-bound"


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def recouple(a, b, c, d, limit=None):
    """Rows ell, columns k of sqrt((k+1)(ell+1)) {a b k; c d ell} in doubled labels."""
    ks = range(max(abs(a - b), abs(c - d)), min(a + b, c + d) + 1, 2)
    ls = range(max(abs(a - d), abs(b - c)), min(a + d, b + c) + 1, 2)
    require((a + b + c + d) % 2 == 0 and len(ks) == len(ls), "triangle")
    if not ks:
        return {}
    A, B, C, D = (x * (x + 2) for x in (a, b, c, d))
    diag = {}
    off = {ks[-1] + 2: arb(0)}
    for k in ks[1:]:
        u = k * (k + 2)
        diag[k] = B + C + arb((u + B - A) * (D - C - u)) / (2 * u)
        off[k] = (
            arb(
                (k * k - (a - b) ** 2)
                * ((a + b + 2) ** 2 - k * k)
                * (k * k - (c - d) ** 2)
                * ((c + d + 2) ** 2 - k * k)
            )
            / (16 * k * k * (k * k - 1))
        ).sqrt()
    rows = {}
    for ell in ls:
        if limit is not None and ell > limit:
            break
        # The saturated triangle at k_max leaves only z=(a+b+c+d)/2.
        v = arb((-1) ** ((a + b + c + d) // 2))
        u = arb(0)
        t = ell * (ell + 2)
        col = [v]
        for k in ks[:0:-1]:
            v, u = ((t - diag[k]) * v - off[k + 2] * u) / off[k], v
            col.append(v)
        norm = sum(x * x for x in col).sqrt()
        require(norm > 0, "unresolved normalization")
        rows[ell] = dict(zip(ks, (x / norm for x in reversed(col)), strict=True))
    return rows


def identity(n):
    M = arb_mat(n, n)
    for i in range(n):
        M[i, i] = 1
    return M


def positive(A):
    """Prove strict positivity by interval diagonal dominance after congruence."""
    n = A.nrows()
    require(n == A.ncols() and A.overlaps(A.transpose()), "symmetry")
    if not n:
        return
    q = np.array(A.tolist(), dtype=float)
    L = np.linalg.cholesky(q)
    R = arb_mat(np.linalg.inv(L).tolist())
    Y = R * A * R.transpose()
    for i, row in enumerate(Y.tolist()):
        require(
            row.pop(i) > sum(abs(v) for v in row), "inconclusive diagonal dominance"
        )


def numeric_data(path):
    return [int(x) for x in path.read_text(encoding="ascii").split()]


def read_scalar():
    for path, d, end in [(SIX, 6, 25), (EIGHT, 8, 42)]:
        data = iter(numeric_data(path / "two.txt"))
        for n in range(d, end + 1):
            a, h = ([next(data) for i in range(n + 1)] for _ in range(2))
            require(min(a + h[d:]) >= 0, "dual signs")
            f = recouple(n, n, n, n)
            for k in range(n + 1):
                sign = (-1) ** (n - k)
                z = sum(
                    (sign * a[ell] + (2 - sign) * h[ell])
                    * f[2 * ell][2 * k]
                    * (arb(2 * ell + 1) / (2 * k + 1)).sqrt()
                    for ell in range(n + 1)
                )
                require(z < 0, "scalar separator")
        require(next(data, None) is None, "trailing data")
        print(f"PASS scalar n={d}..{end}", flush=True)


def swaps(n):
    out = {}
    for j in range(n % 2, 3 * n + 1, 2):
        f = recouple(n, n, n, j)
        out[j] = {
            (a // 2, b // 2): v * (-1) ** (n + (a + b) // 2)
            for a, row in f.items()
            for b, v in row.items()
        }
    return out


def read_three(n, d, path):
    data = iter(numeric_data(path / f"three{n}.txt"))
    S = swaps(n)
    labs = {j: list(range(abs(n - j) // 2, min((n + j) // 2, n) + 1)) for j in S}
    Y = {}
    Z = {j: {} for j in S}
    rev = {j: {} for j in S}
    tests = {}
    for a in range(n + 1):
        for b in range(a, n + 1):
            tests[a, b] = {ell: next(data) for ell in range(b - a, min(d, a + b + 1))}
    blocks = []
    for j, label in labs.items():
        p = [v for v in label if (v - n) % 2 == 0]
        if p:
            blocks.append(len(p))
        Y[j] = {}
        for indices in (p, sorted(set(label) - set(p))):
            for i, a in enumerate(indices):
                for b in indices[i:]:
                    Y[j][a, b] = Y[j][b, a] = next(data)
        positive(arb_mat([[Y[j].get((a, b), 0) for b in label] for a in label]))
    require(next(data, None) is None, "trailing data")
    for (a, b), weights in tests.items():
        for ell, row in recouple(2 * a, n, n, 2 * b, 2 * d - 2).items():
            for j, u in row.items():
                Z[j][a, b] = (
                    Z[j].get((a, b), 0) + (-1) ** ((n + j) // 2) * weights[ell // 2] * u
                )
        # Direct reversal. Spins a,b are integral, the other two are n/2.
        for j, row in recouple(2 * a, n, 2 * b, n).items():
            rev[j][a, b] = rev[j][b, a] = (-1) ** n * sum(
                u * Y[k].get((a, b), 0) for k, u in row.items()
            )
    for j, label in labs.items():

        def block(t):
            return arb_mat([[t[j].get((a, b), 0) for b in label] for a in label])

        R = block(S)
        B = (R - identity(len(label)) * arb(0.5)) * block(Z)
        M = B + B.transpose() - 2 * block(rev)
        T = arb_mat(len(label), len(label))
        for i, a in enumerate(label):
            T[i, i] = (-1) ** (n - a)
        H = M + R * (M + T * M * T) * R
        p = [i for i, a in enumerate(label) if (a - n) % 2 == 0]
        if p:
            positive(arb_mat([[H[i, k] for k in p] for i in p]))
    print(
        f"PASS three n={n}, {sum(map(len,tests.values()))} weights, {len(blocks)} restrictions, largest {max(blocks)}",
        flush=True,
    )


def canonical(a, b, c, e):
    return min((a, b, c, e), (c, e, a, b), (b, a, e, c), (e, c, b, a))


def spins(x, y, k):
    return [(a, b) for a in x for b in y if abs(a - b) <= k <= a + b]


def permute(n, k, S, rows, cols):
    """F23 using one matrix product per first-spin pair."""
    change = {}
    for a, b in rows + cols:
        if a not in change:
            change[a] = recouple(2 * a, n, n, 2 * k)
    # First transform b to the intermediate three-spin label j.
    left = {}
    right = {}
    for a, b in rows:
        left.setdefault(a, []).append(b)
    for c, e in cols:
        right.setdefault(c, []).append(e)
    dest = []
    for a, B in left.items():
        lines = [[] for b in B]
        for c, E in right.items():
            shared = sorted(set(change[a][2 * B[0]]) & set(change[c][2 * E[0]]))
            if shared:
                A = arb_mat([[change[a][2 * b][j] for j in shared] for b in B])
                G = arb_mat(
                    [
                        [change[c][2 * e][j] * S[j][a, c] * (-1) ** (a + c) for e in E]
                        for j in shared
                    ]
                )
                r = (A * G).tolist()
            else:
                r = [[0] * len(E)] * len(B)
            for x, y in zip(lines, r):
                x.extend(y)
        dest.extend(lines)
    return arb_mat(dest)


def inputs(path, n):
    if n == 27:
        return iter(numeric_data(path / "four27.txt"))
    with lzma.open(path / f"four{n}.txt.xz", "rt", encoding="ascii") as f:
        v = [int(x) for x in f.readline().split()]
        scale = int(f.readline())
        require(scale > 0, "positive factor")
        for line in f:
            v.extend(int(x) * scale for x in line.split())
    return iter(v)


def detectors(n, d, S, pos, neg, data):
    # First recouple pairs of test ranks to b,e. This gives one coefficient
    # per (a,c),(b,e),L. Then recouple L to the block label k.
    entries = {}
    count = 0
    for ell in range(1, 2 * d - 1):
        ps = [
            (p, q)
            for p, q in spins(range(d), range(d), ell)
            if p < q or p == q and ell % 2
        ]
        if not ps:
            continue
        ac = spins(pos, neg, ell)
        V = permute(n, ell, S, ac, ps)
        W = arb_mat(len(ac), len(ps), [next(data) for _ in range(len(ac) * len(ps))])
        count += len(ac) * len(ps)
        for (a, c), row in zip(ac, (W * V.transpose()).tolist()):
            for (b, e), t in zip(ac, row):
                entries.setdefault((a, b, c, e), {})[ell] = t * (-1) ** (b + c + ell)
    result = [{} for _ in range(2 * n - 1)]
    while entries:
        (a, b, c, e), weights = entries.popitem()
        f = recouple(2 * a, 2 * b, 2 * e, 2 * c, 2 * max(weights))
        for k in f[2 * max(weights)]:
            if k // 2 < len(result):
                result[k // 2][a, b, c, e] = (-1) ** (k // 2) * sum(
                    t * f[2 * ell][k] for ell, t in weights.items()
                )
    print(f"n={n} detection weights {count}", flush=True)
    return result


def cones(n, neg, data):
    labels = [spins(neg, neg, k) for k in range(2 * n - 1)]
    transpose = [{} for _ in labels]
    # Group all entries for one quadruple of external spins into a column.
    packed = {}
    count = 0
    for k, lab in enumerate(labels):
        block = {}
        for i, (a, b) in enumerate(lab):
            for c, e in lab[i:]:
                t = canonical(a, b, c, e)
                if t not in block:
                    v = next(data)
                    count += 1
                    block[t] = v
                    packed.setdefault(t, []).append(v)
        positive(
            arb_mat([[block[canonical(a, b, c, e)] for c, e in lab] for a, b in lab])
        )
    require(next(data, None) is None, "trailing integers")
    print(
        f"n={n} cone weights {count}, largest block {max(map(len,labels))}", flush=True
    )
    while packed:
        (a, b, c, e), y = packed.popitem()
        f = recouple(2 * a, 2 * b, 2 * c, 2 * e)
        t = canonical(a, e, c, b)
        for ell, row in f.items():
            transpose[ell // 2][t] = sum(
                v * u for v, u in zip(row.values(), y, strict=True)
            )
    return labels, transpose


def read_four(n, d, path):
    data = inputs(path, n)
    S = swaps(n)
    pos = range(n % 2, n + 1, 2)
    neg = range(1 - n % 2, n, 2)
    tests = detectors(n, d, S, pos, neg, data)
    labels, rev = cones(n, neg, data)
    for k, ng in enumerate(labels):
        pp = spins(pos, pos, k)
        B = permute(n, k, S, pp, ng)
        M = permute(n, k, S, ng, ng)
        T = arb_mat([[tests[k].get((a, b, c, e), 0) for c, e in ng] for a, b in pp])
        Y = arb_mat([[rev[k][canonical(a, b, c, e)] for c, e in ng] for a, b in ng])
        D = B.transpose() * T - Y
        Id = identity(len(ng))
        H = D + D.transpose() + (Id - 2 * M) * (1 << 90)
        # Reduce the scale of the penalty on the complement of the physical
        # space. A strict test after any square congruence suffices.
        R = (M * (M + Id)) * (arb(4) / 3) + Id * (arb(2) ** -32)
        positive(R.transpose() * H * R)
        if k % 10 == 0:
            print(f"n={n} k={k} passed", flush=True)
    print(f"PASS four n={n}, {len(labels)} blocks", flush=True)


def audit(n):
    if not n:
        read_scalar()
        return
    require(n in (26, 27, 43, 44, 45, 46), "unsupported length")
    d, path = (6, SIX) if n < 40 else (8, EIGHT)
    if n in (26, 43, 44):
        read_three(n, d, path)
    else:
        read_four(n, d, path)


if __name__ == "__main__":
    ctx.prec = 384
    ctx.threads = 1
    for length in map(int, sys.argv[1:] or (0, 26, 27, 43, 44, 45, 46)):
        start = perf_counter()
        audit(length)
        print(f"elapsed {perf_counter()-start:.3f}s", flush=True)
