"""Reproduce the search for isolated orbits. Candidate generation is outside the proof."""

import argparse
from math import comb, sqrt
from pathlib import Path
from time import perf_counter
import warnings

from validate import SEED
from frames import divisor, indices, project
from jacobian import require
import numpy as np
from scipy.linalg import LinAlgWarning, solve
from scipy.sparse import csr_matrix


def decode(x):
    a, b = np.split(x, 2)
    return (a + 1j * b).reshape(-1, 2)


def physical(n, d):
    """Orthonormal Hermitian basis of the erased-operator span, identity first."""
    for k in range(d):
        w = np.array([sqrt(comb(i + k, k) * comb(n - i, k)) for i in range(n + 1 - k)])
        w /= np.linalg.norm(w)
        u = np.linspace(-1, 1, len(w))
        previous = 0.0
        for ell in range(d - k):
            a = np.diag(w, k)
            if not k:
                yield a
            else:
                yield (a + a.T) / sqrt(2)
                yield 1j * (a - a.T) / sqrt(2)
            v = u * w - previous
            norm = np.linalg.norm(v)
            previous, w = norm * w, v / norm


def equations(n, d):
    row = csr_matrix(np.vstack(list(physical(n, d))))

    def both(x):
        a = (row @ decode(x)).reshape(-1, n + 1, 2)
        J = np.empty((1 + 3 * d * d, n + 1, 2), complex)
        J[0] = a[0]
        J[1::3] = a
        J[1::3, :, 1] *= -1
        J[2::3] = a[:, :, ::-1]
        J[3::3] = 1j * a[:, :, ::-1]
        J[3::3, :, 0] *= -1
        A = J.reshape(len(J), -1)
        G = np.concatenate((A.real, A.imag), axis=1)
        F = G @ x
        F[0] -= 2 / sqrt(n + 1)
        return F, 2 * G

    def value(x):
        v = decode(x)
        a = (row @ v).reshape(-1, n + 1, 2)
        A = (v.conj().T @ a).reshape(-1, 4)
        F = np.empty(1 + 3 * d * d)
        F[0] = A[0, 0].real + A[0, 3].real - 2 / sqrt(n + 1)
        F[1::3] = A[:, 0].real - A[:, 3].real
        F[2::3] = 2 * A[:, 1].real
        F[3::3] = 2 * A[:, 1].imag
        return F

    return both, value


def embed(n, group):
    if group == "I":
        return None
    ids = indices(n, group)
    D = divisor(n, group)
    metric = np.tile([sqrt(comb(n, i)) for i in range(n + 1)], 4)
    for k in (1, 3):
        metric[k * (n + 1) : (k + 1) * (n + 1)] /= sqrt(D)
    columns = []
    for i in ids[: len(ids) // 2]:
        x = [0] * len(metric)
        x[i] = 1
        u, factor = project(n, group, x)
        col = metric * np.array(u, float) / (factor * metric[i])
        columns.append(col[: 2 * (n + 1)].reshape(2, -1).T.ravel())
    A = np.array(columns).T
    if group in ("T", "O"):
        U, s, _ = np.linalg.svd(A, full_matrices=False)
        A = U[:, s > 1.0e-9]
    else:
        A /= np.linalg.norm(A, axis=0)
    return np.kron(np.eye(2), A)


def reduce_system(both, value, L):
    """Discard identically zero rows after restriction to a symmetry subspace."""
    m = L.shape[1]
    if m > 120:

        def restricted(x):
            z, J = both(L @ x)
            return z, J @ L

        return restricted, lambda x: value(L @ x)
    op = (
        np.array([both(t)[1] @ L for t in L.T]).transpose(1, 0, 2).reshape(-1, m * m)
        / 2
    )
    D, Q = np.linalg.eigh(op @ op.T)
    R = Q[:, D > 1e-10].T
    A = (R @ op).reshape(-1, m)
    b = R @ value(L[:, 0] * 0)

    def f(x):
        G = (A @ x).reshape(-1, m)
        return G @ x + b, 2 * G

    return f, lambda x: (A @ x).reshape(-1, m) @ x + b


def solve_one(both, value, start, iters):
    x = start / sqrt(start @ start / 2)
    damping = 0.001
    for _ in range(iters):
        z, J = both(x)
        val = z @ z
        if val < 1.0e-24:
            return x
        wide = len(z) < len(x)
        A = J @ J.T if wide else J.T @ J
        rhs = z if wide else J.T @ z
        damping = max(1e-15, min(damping, sqrt(val) * 0.01))
        for _ in range(10):
            A.flat[:: len(A) + 1] += damping
            try:
                dx = solve(A, rhs, assume_a="pos", check_finite=False)
            except (np.linalg.LinAlgError, LinAlgWarning):
                A.flat[:: len(A) + 1] -= damping
                damping *= 10
                continue
            if wide:
                dx = J.T @ dx
            new = value(x - dx)
            cost = new @ new
            if cost < val:
                pred = val - np.linalg.norm(z - J @ dx) ** 2
                ratio = (val - cost) / pred if pred > 0 else 0
                x -= dx
                if ratio > 0.75:
                    damping *= 0.3
                if ratio < 0.2:
                    damping *= 2
                break
            A.flat[:: len(A) + 1] -= damping
            damping *= 5
        else:
            break
    return None


def distinguish(n):
    w = np.arange(n + 1)
    k = np.diag(np.sqrt(w[1:] * w[:0:-1]), 1)
    S = np.array([k + k.T, 1j * (k.T - k), np.diag(n - 2 * w)]) / n

    def accepts(V, group):
        B = S @ V
        m = np.einsum("ij,kij->k", V.conj(), B).real
        Q = np.einsum("aij,bij->ab", B.conj(), B).real
        if group == "I":
            return abs(np.linalg.det([m, Q @ m, Q @ Q @ m])) > 1e-15
        if group == "T":
            return abs(np.trace(B[0].conj().T @ S[1] @ B[2]).real) > 1e-9
        if group == "O":
            return True
        q = int(group[1])
        if group[0] == "D" and q == 2:
            return min(np.diff(np.sort(Q.diagonal()))) > 1e-7
        axis = m[2] if group[0] == "C" else Q[2, 2] - Q[0, 0]
        return abs(axis) > 1e-8 and max(abs((V[q:].conj() * V[:-q]).sum(axis=1))) > 1e-7

    return accepts


def encode(n, group, V):
    w = V.T.copy()
    w[1] *= sqrt(divisor(n, group))
    a = np.concatenate((w.real.ravel(), w.imag.ravel()))
    return [round(float(a[i]) * SEED) for i in indices(n, group)]


def search(d, targets, out, seed, limit):
    n = 3 * d * d // 4 + 1
    full = equations(n, d)
    accepts = distinguish(n)
    seen = set()
    for group, count in targets.items():
        L = embed(n, group)
        m = 4 * (n + 1) if L is None else L.shape[1]
        both, value = full if L is None else reduce_system(*full, L)
        rng = np.random.default_rng(seed)
        num = 0
        start = perf_counter()
        for trial in range(1, limit + 1):
            x = solve_one(both, value, rng.normal(size=m), max(125, 2 * d * d))
            if x is None:
                continue
            V = decode(x if L is None else L @ x)
            if not accepts(V, group):
                continue
            fp = (
                np.linalg.norm(V.T @ (V[::-1] * (-1) ** np.arange(n + 1)[:, None])) ** 2
            )
            key = round(float(fp), 9)
            if key in seen:
                continue
            seen.add(key)
            print(d, group, *encode(n, group, V), file=out, flush=True)
            num += 1
            if num == count:
                break
        print(
            f"d={d} {group} {num}/{count} from {trial} starts {perf_counter()-start:.1f} s",
            flush=True,
        )
        require(num == count, "increase the trial limit or change the random seed")


def main():
    from replay import TARGETS

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("distances", type=int, nargs="*")
    p.add_argument("--seed", type=int, default=12)
    p.add_argument("--limit", type=int, default=5000)
    p.add_argument("--sample", action="store_true")
    args = p.parse_args()
    warnings.simplefilter("error", LinAlgWarning)
    with args.output.open("x", encoding="ascii") as out:
        for d in args.distances or TARGETS:
            counts = TARGETS[d]
            search(
                d,
                {k: 1 for k in counts} if args.sample else counts,
                out,
                args.seed,
                args.limit,
            )


if __name__ == "__main__":
    main()
