"""Equations of time-reversal-invariant symmetric qubit codes.

String coordinates: f_w is the amplitude of each n-bit string of Hamming weight w, with inner
product <f, g> = sum_w C(n,w) conj(f_w) g_w. Time reversal is (Theta f)_w = (-1)^w conj(f_{n-w})
and maps a rank-l Hermitian operator H to (-1)^l H.

Odd n (Theta^2 = -1), `forms`: the code is the Kramers plane span{f, Theta f}. Even-rank
conditions hold automatically, so distance >= d (d odd) iff for every odd l < d and every q
    A_lq = <f, T_lq f> = 0   and   B_lq = <f, T_lq Theta f> = 0,
with T_lq the integer spherical tensors of `tensors`. A_l,-q is a real multiple of conj(A_lq)
(checked exactly by `check_tensors`) and A_l0 is real, so A is kept for q >= 0 only.
Unknowns y = (Re, Im) with f_w = 2^-s_w (y_w + i y_{N+w}).

Even n (Theta^2 = +1), `real_forms`: both words are fixed by Theta, f = M a and g = M b with
real a, b (`real_basis`). For a Hermitian H of rank l, <f, H g> is real for even l and
imaginary with <f, H f> = 0 for odd l; `real_forms` verifies this exactly for every basis
operator and keeps <f,Hf> - <g,Hg> and <f,Hg> (even l) or Im <f,Hg> (odd l). Unknowns y = (a, b).

s_w = bitlength(C(n,w)) // 2 keeps every coordinate of a unit code vector near 1.
"""
from math import comb

import numpy as np


def tensors(n, lmax):
    """(l, q) -> v with T_lq e_w = v[w] e_{w-q}, for 1 <= l <= lmax and -l-1 <= q <= l.

    T_ll = (J+)^l and T_l,q-1 = [J-, T_lq], where J+ e_w = (n-w+1) e_{w-1} and
    J- e_w = (w+1) e_{w+1} act on string coordinates. T_l,-l-1 must vanish.
    """
    N = n + 1
    out = {}
    for l in range(1, lmax + 1):
        v = [0] * N
        for w in range(l, N):
            p = 1
            for i in range(l):
                p *= n - w + i + 1
            v[w] = p
        q = l
        out[(l, q)] = v
        while q >= -l:
            new = [0] * N
            for w in range(N):
                if not 0 <= w - q + 1 <= n:
                    continue
                a = v[w] * (w - q + 1) if 0 <= w - q <= n else 0
                b = (w + 1) * v[w + 1] if w + 1 <= n and 0 <= w + 1 - q <= n else 0
                new[w] = a - b
            v = new
            q -= 1
            out[(l, q)] = v
    return out


def check_tensors(n, T, lmax):
    """Exact checks: each chain closes at rank l, T_l,-q is a real multiple of the adjoint of
    T_lq, and the chain is nonzero. Raises ValueError on failure (asserts vanish under -O)."""
    for l in range(1, lmax + 1):
        if any(T[(l, -l - 1)]):
            raise ValueError(f"rank {l} chain does not close")
        for q in range(-l, l + 1):
            if not any(T[(l, q)]):
                raise ValueError(f"T_{l},{q} vanishes")
        for q in range(1, l + 1):
            # (D T_l,-q)[a+q, a] versus (D T_lq)[a, a+q], one common ratio num/den
            lhs = [comb(n, a + q) * T[(l, -q)][a] for a in range(n + 1 - q)]
            rhs = [comb(n, a) * T[(l, q)][a + q] for a in range(n + 1 - q)]
            k = next(i for i, x in enumerate(rhs) if x)
            num, den = lhs[k], rhs[k]
            if num == 0 or any(x * den != num * y for x, y in zip(lhs, rhs)):
                raise ValueError(f"T_{l},-{q} is not a multiple of the adjoint of T_{l},{q}")


def scales(n):
    return [comb(n, w).bit_length() // 2 for w in range(n + 1)]


def forms(n, ranks, T):
    """Real quadratic forms F_k(y) = sum_{p<=q} c[p,q] y_p y_q / 2^E with integer c.

    Each A_lq, B_lq real or imaginary part is divided by a power of two so that its largest
    coefficient lies in [1/2, 1); the zero set is unchanged.
    """
    N = n + 1
    s = scales(n)
    out = []
    for l in ranks:
        for q in range(-l, l + 1):
            v = T[(l, q)]
            pairs = [(b - q, b, comb(n, b - q) * v[b]) for b in range(N) if 0 <= b - q <= n and v[b]]
            for kind in ("A", "B"):
                if kind == "A" and q < 0:
                    continue
                for part in ("re",) if kind == "A" and q == 0 else ("re", "im"):
                    acc = {}
                    for a, b, c in pairs:
                        if kind == "A":
                            bb, cc = b, c
                            ra, ia, rb, ib = a, N + a, bb, N + bb
                            # conj(f_a) f_b
                            mono = [(ra, rb, 1), (ia, ib, 1)] if part == "re" else [(ra, ib, 1), (ia, rb, -1)]
                        else:
                            bb, cc = n - b, c * (-1) ** b
                            ra, ia, rb, ib = a, N + a, bb, N + bb
                            # conj(f_a) conj(f_{n-b})
                            mono = [(ra, rb, 1), (ia, ib, -1)] if part == "re" else [(ra, ib, -1), (ia, rb, -1)]
                        e = s[a] + s[bb]
                        for x, y, sg in mono:
                            acc.setdefault((min(x, y), max(x, y)), []).append((sg * cc, e))
                    out.append(((kind, l, q, part),) + _row(acc))
    return out


def _row(acc):
    """{monomial: [(integer, exponent)]} -> (integer coefficients, E) for sum c y_p y_q / 2^E,
    divided by a power of two so the largest coefficient lies in [1/2, 1)."""
    emax = max(e for lst in acc.values() for _, e in lst)
    coef = {}
    for key, lst in acc.items():
        num = sum(c * 2 ** (emax - e) for c, e in lst)
        if num:
            coef[key] = num
    return coef, max(abs(c) for c in coef.values()).bit_length()


def real_basis(n):
    """For even n: w -> [(j, (re, im))] with 2^s_w f_w = sum (re + i im) a_j, Theta f = f."""
    basis = {}
    for w in range(n // 2):
        sg = (-1) ** w
        basis[w] = [(2 * w, (1, 0)), (2 * w + 1, (0, 1))]
        basis[n - w] = [(2 * w, (sg, 0)), (2 * w + 1, (0, -sg))]
    basis[n // 2] = [(n, (1, 0) if (n // 2) % 2 == 0 else (0, 1))]
    return basis


def real_forms(n, ranks, T):
    """Forms in y = (a, b) for real codes on even n; rank 0 gives equal norms and orthogonality.
    Raises ValueError if a basis operator breaks the time-reversal parity pattern."""
    N = n + 1
    s = scales(n)
    emax = 2 * max(s)
    mu = real_basis(n)
    out = []
    for l in ranks:
        for q in range(0, l + 1):
            if l == 0:
                P = {(w, w): comb(n, w) for w in range(N)}
            else:
                v = T[(l, q)]
                P = {(b - q, b): comb(n, b - q) * v[b] for b in range(N) if 0 <= b - q <= n and v[b]}
            if q == 0:
                ops = [("h", {k: (c, 0) for k, c in P.items()})]
            else:
                re, im = {}, {}
                for (x, y), c in P.items():  # H_re = P + P^T, H_im = i (P - P^T)
                    re[(x, y)] = re.get((x, y), 0) + c
                    re[(y, x)] = re.get((y, x), 0) + c
                    im[(x, y)] = im.get((x, y), 0) + c
                    im[(y, x)] = im.get((y, x), 0) - c
                ops = [("re", {k: (c, 0) for k, c in re.items()}),
                       ("im", {k: (0, c) for k, c in im.items()})]
            for name, G in ops:
                # bilinear coefficient of x_j y_k in <f(x), H f(y)>, Gaussian integers over 2^e
                bil = {}
                for (x, y), (gr, gi) in G.items():
                    for j, (ur, ui) in mu[x]:
                        for k, (vr, vi) in mu[y]:
                            cr, ci = ur * gr + ui * gi, ur * gi - ui * gr  # conj(u) * g
                            br, bi = cr * vr - ci * vi, cr * vi + ci * vr  # * v
                            bil.setdefault((j, k), []).append((br, bi, s[x] + s[y]))
                part = 0 if l % 2 == 0 else 1
                exact = {key: [sum(t[i] * 2 ** (emax - t[2]) for t in lst) for i in (0, 1)]
                         for key, lst in bil.items()}
                for (j, k), val in exact.items():
                    if val[1 - part] or (part and val[1] + exact.get((k, j), [0, 0])[1]):
                        raise ValueError(f"rank {l} q {q} {name}: parity pattern fails at ({j},{k})")
                rows = [("ab", 1)] if l % 2 else [("aa-bb", 0), ("ab", 0)]
                for kind, _ in rows:
                    acc = {}
                    for (j, k), lst in bil.items():
                        for t in lst:
                            c = t[part]
                            if not c:
                                continue
                            if kind == "ab":
                                acc.setdefault((j, N + k), []).append((c, t[2]))
                            else:
                                acc.setdefault((min(j, k), max(j, k)), []).append((c, t[2]))
                                acc.setdefault((N + min(j, k), N + max(j, k)), []).append((-c, t[2]))
                    out.append(((kind, l, q, name),) + _row(acc))
    return out


class FloatSystem:
    """Float64 evaluation of `forms` for searching and choosing frozen coordinates."""

    def __init__(self, fs, size):
        rows, P, Q, C = [], [], [], []
        for k, (_, coef, E) in enumerate(fs):
            for (p, q), c in coef.items():
                rows.append(k)
                P.append(p)
                Q.append(q)
                C.append(c / 2 ** E)
        self.rows, self.P, self.Q = np.array(rows), np.array(P), np.array(Q)
        self.C = np.array(C)
        self.m, self.size = len(fs), size

    def res(self, y):
        return np.bincount(self.rows, weights=self.C * y[self.P] * y[self.Q], minlength=self.m)

    def jac(self, y):
        J = np.zeros((self.m, self.size))
        np.add.at(J, (self.rows, self.P), self.C * y[self.Q])
        np.add.at(J, (self.rows, self.Q), self.C * y[self.P])
        return J


def odd_ranks(d):
    return [l for l in range(1, d) if l % 2 == 1]
