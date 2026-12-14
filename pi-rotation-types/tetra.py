"""Eliminate all but two tetrahedral planes at n=28, including singular possibilities."""

from math import comb, gcd, lcm
from time import perf_counter
import sympy as sp

from frames import kraw
from jacobian import require

t, s, z, a, b, c = sp.symbols("t s z a b c")


def primitive(M):
    M = M * lcm(*(v.as_numer_denom()[1] for v in M))
    return M / gcd(*M)


def integer(p, *vars):
    return sp.Poly(p, *vars).clear_denoms(convert=True)[1].primitive()[1].as_expr()


def coprime(p, q, var):
    require(sp.degree(sp.gcd(p, q), var) == 0, "unexpected common factor")


def frames():
    """Columns for the trivial and two nonreal characters of the tetrahedron."""
    n = 28
    K = sp.Matrix(kraw(n))
    w = sp.diag(*[(-1) ** (1 + i // 2) if i % 2 == 0 else 0 for i in range(29)])
    L = K * w / (1 << 14)

    def pair(j):
        return sp.Matrix([int(i in {j, n - j}) for i in range(29)])

    P, R = (primitive((sp.eye(29) + L + L**2) * pair(j)) for j in (0, 2))
    F = sp.Matrix.hstack(*[(sp.eye(29) * 2 - L - L**2) * pair(j) for j in (2, 6, 10)])
    G = F + 2 * L * F
    require(P.row_join(R).row_join(F).row_join(G).rank() == 8, "basis rank")
    require(L * P == P and L * R == R and 2 * L * G == -3 * F - G, "cycle action")
    require(w * P == -P and w * R == R and w * F == F and w * G == -G, "supports")
    return P, R, F, G


def operators():
    n = 28
    P, R, F, G = frames()

    def power(k):
        return sp.diag(*[comb(n, i) * (n - 2 * i) ** k for i in range(n + 1)])

    def skew(k):
        W = sp.zeros(n + 1)
        for i in range(n - k + 1):
            W[i, i + k] = comb(n - k, i) * (n - k - 2 * i)
        return W - W.T

    def triv(k):
        W = power(k)
        return sp.diag((P.T * W * P)[0], 3 * (R.T * W * R)[0])

    def form(W, sign=1):
        return G.T * W * G + 3 * sign * F.T * W * F

    N = form(power(0))
    M = form(power(4))
    C = G.T * skew(2) * F - F.T * skew(2) * G
    # The entire trivial character space fails a diagonal test.
    B0, B4 = triv(0), triv(4)
    require(B0[0, 0] * B4[1, 1] != B0[1, 1] * B4[0, 0], "trivial sector")

    # Off-diagonal conditions for a trivial line and a nontrivial one.
    rows = []
    for W in (power(2), power(4), skew(4)):
        rows.append(sp.Matrix([[1, t]]) * (P.T * W * G).col_join(-3 * R.T * W * F))
    A = sp.Matrix.vstack(*rows)
    det = integer(A.det(), t)
    target = integer((57 * t - 1) * (3933 * t**2 - 13), t)
    require(
        sp.expand(det - target) == 0 or sp.expand(det + target) == 0,
        "mixed determinant",
    )
    require(
        sp.degree(det, t) == 3 and sp.count_roots(det, -sp.oo, sp.oo) == 3,
        "mixed roots",
    )
    v = A[0, :].cross(A[1, :]).T
    coprime(det, v[0], t)
    u = sp.Matrix([1, t])
    diff = (v.T * M * v)[0] * (u.T * B0 * u)[0] - (v.T * N * v)[0] * (u.T * B4 * u)[0]
    coprime(det, integer(diff, t), t)
    out = [N, C, M, form(power(2), -1), form(power(4), -1), form(skew(4), -1)]
    return [primitive(x) for x in out]


def basis(forms):
    """Make the alternating form a single two-by-two block."""
    _, _, _, S, T, A = forms
    require(A.rank() == 2, "alternating rank")
    k = primitive(A.nullspace()[0])
    u, v = map(primitive, (S * k).T.nullspace())
    v = primitive(v * (u.T * T * k)[0] - u * (v.T * T * k)[0])
    change = sp.Matrix.hstack(k, u, v)
    require(
        change
        == sp.Matrix([[325413, -8970, 16445], [10868, 121, -796], [1597, 0, 53]]),
        "coordinate change",
    )
    N, C, M, S, T, A = [primitive(change.T * W * change) for W in forms]
    require(
        A[0, :] == sp.zeros(1, 3) and S[0, 1] == S[0, 2] == T[0, 2] == 0, "sparse rows"
    )
    require(
        S[0, 0] * T[0, 1] != 0 and S[2, 2] * T[0, 0] != S[0, 0] * T[2, 2],
        "infinite parameter",
    )
    require(C[0, 0] * N[2, 2] + N[0, 0] * C[2, 2] != 0, "first axis")

    # A two-plane in one nonreal sector would give a linear factor.
    pencil = integer((C + t * M + s * N).det(), t, s)
    disc = sp.discriminant(pencil, s)
    require(sp.degree(disc, t) == 6, "pencil degree")
    coprime(disc, sp.diff(disc, t), t)
    return (N, C, M, S, T), change


def diagonal(N, C, M, S, T):
    """Equations G=E=Z=0 for one line in each nonreal sector."""
    k = sp.Matrix([1, 0, 0])
    e = sp.Matrix([0, 1, t])
    q = -(e.T * S * e)[0] / S[0, 0]
    p = sp.expand(-((e.T * T * e)[0] + T[0, 0] * q) / T[0, 1])
    h = sp.expand(p**2 - 4 * q)
    u = e + p * k / 2
    v = u.subs(t, s)
    hs = h.subs(t, s)
    Z = z * z - h * hs

    def parts(W):
        return (4 * (u.T * W * v)[0] + z * W[0, 0], (k.T * W * v)[0], (k.T * W * u)[0])

    n, r, j = parts(N)
    m, y, w = parts(C)
    f, g, beta = parts(M)
    G = m * n - 4 * (h * y * r + hs * w * j + z * (y * j + w * r))
    E = h * (n * g - f * r) + z * (n * beta - f * j)

    def reduced(eq):
        return integer(sp.Poly(eq, z).rem(sp.Poly(Z, z)).as_expr(), t, s, z)

    return (reduced(G), reduced(E), integer(Z, t, s, z), h), u


def nonreal(G, E, Z):
    """Eliminate z, then the sum of the two conjugate parameters."""

    def symmetric(p):
        r, rem = sp.symmetrize(p, t, s, formal=True)[:2]
        require(rem == 0, "asymmetric polynomial")
        r = r.subs({sp.Symbol("s1"): a, sp.Symbol("s2"): b})
        require(r.free_symbols <= {a, b, z}, "symmetric coordinates")
        return integer(r, a, b, z)

    rev = E.xreplace({s: t, t: s})
    H = symmetric(G)
    P = symmetric(E + rev)
    Q = symmetric(sp.cancel((E - rev) / (t - s)))
    T = symmetric(Z)

    def eliminate(p, q):
        return integer(sp.resultant(p, q, z).subs(b, (a * a - c) / 4), a, c)

    R = eliminate(H, P)
    S = eliminate(H, Q)
    U = eliminate(H, T)
    V = eliminate(P, Q)
    # Each common solution makes the three univariate resultants vanish.
    first = sp.resultant(R, S, a)
    second = sp.gcd(first, sp.resultant(U, S, a))
    require(
        (sp.degree(first, c), sp.degree(second, c)) == (21, 18), "running gcd degrees"
    )
    r = sp.gcd(second, sp.resultant(V, U, a))
    poly = sp.Poly(r.subs(c, -c), c)
    require(
        poly.degree() == 15 and len(set(sp.sign(v) for v in poly.all_coeffs())) == 1,
        "nonreal exclusion",
    )
    return poly.degree()


def real(G, E, h):
    require(
        sp.degree(h, t) == 4 and sp.count_roots(h, -sp.oo, sp.oo) == 4, "branch points"
    )

    def branch(p, sign):
        return integer(p.subs(s, t).subs(z, sign * h), t)

    coprime(branch(G, 1), branch(E, 1), t)
    last = branch(G, -1)
    require(
        sp.degree(last, t) == 6 and sp.count_roots(last, -sp.oo, sp.oo) == 4,
        "real roots",
    )
    printed(last, h)
    intervals = sp.intervals(last, eps=sp.Rational(1, 10**10))
    signs = []
    for (lo, hi), mult in intervals:
        require(mult == 1 and sp.count_roots(h, lo, hi) == 0, "bad isolating interval")
        signs.append(sp.sign(h.subs(t, lo)))
    require(len(signs) == 4 and signs.count(-1) == 1, "conjugate branch count")
    return signs


K = 6763724800 * t**2 + 23836540560 * t - 2017805361


def printed(last, h):
    """The factorization, the numerator of h and the root intervals as the paper prints them."""
    cubic = (
        26324416921600 * t**3
        + 130929870576960 * t**2
        - 104524921615940 * t
        + 20620028042223
    )
    ratio = sp.cancel(last / ((38920 * t - 14527) * K * cubic))
    require(ratio.is_number and ratio != 0, "printed factorization")
    require(sp.discriminant(cubic, t) < 0, "cubic discriminant")
    numerator = (
        2209741474050447769600 * t**4
        - 7677865130595819192320 * t**3
        + 6438490846315014265856 * t**2
        + 400959280190862079568 * t
        - 322812247226204092829
    )
    ratio = sp.cancel(h / numerator)
    require(ratio.is_number and ratio > 0, "printed numerator")

    def cents(lo):
        return sp.Rational(lo, 100), sp.Rational(lo + 1, 100)

    for lo, hi in (cents(-570), cents(-361), (sp.Rational(82, 1000), sp.Rational(83, 1000)),
                   (sp.Rational(373, 1000), sp.Rational(374, 1000))):
        require(sp.count_roots(last, lo, hi) == 1, "printed root interval")
    for lo, hi in (cents(-23), cents(21), cents(151), cents(196)):
        require(sp.count_roots(h, lo, hi) == 1, "printed branch interval")


def construction(change, u, h):
    """Check all raw tests in the exact quadratic extension and the next nonzero shift."""
    lo, hi = sp.Rational(82, 1000), sp.Rational(83, 1000)
    require(
        sp.count_roots(K, lo, hi) == 1
        and sp.count_roots(h, lo, hi) == 0
        and h.subs(t, lo) < 0,
        "selected root",
    )
    require(sp.Poly(K, t).is_irreducible, "quadratic polynomial")
    _, _, F, G = frames()
    k = sp.Matrix([1, 0, 0])

    def rem(x):
        return sp.rem(x, K, t, domain=sp.QQ)

    # Columns are real part and coefficient of sqrt(h), with sqrt(h) imaginary.
    A = (change * u.row_join(k / 2)).applyfunc(rem)
    f, g = F * A, G * A

    def contract(a, i, b, j, m):
        B = sp.zeros(2, 2)
        for w in range(29 - m):
            B += comb(28 - m, w) * (a[w + i, :].T * b[w + j, :])
        return B

    def vanishes(B):
        return rem(B[0, 0] - h * B[1, 1]) == 0 and rem(B[0, 1] - B[1, 0]) == 0

    for i in range(6):
        for j in range(6):
            require(
                vanishes(3 * contract(f, i, f, j, 5) - contract(g, i, g, j, 5)),
                "raw diagonal",
            )
            require(vanishes(contract(f, i, g, j, 5)), "raw off-diagonal")
    require(
        any(not vanishes(contract(f, i, g, j, 6)) for i in range(7) for j in range(7)),
        "next order",
    )
    # Conjugation changes the first coordinate in the basis returned by basis().
    require(
        (F * change).rank() == 3 and u[1] == 1 and k[1] == 0 and k[0] == 1,
        "distinct conjugates",
    )


def main():
    start = perf_counter()
    forms, change = basis(operators())
    (G, E, Z, h), u = diagonal(*forms)
    construction(change, u, h)
    degree = nonreal(G, E, Z)
    signs = real(G, E, h)
    print(
        f"degree {degree} with one coefficient sign after negation, real branch signs {signs}"
    )
    print(
        f"PASS exactly two planes at fixed tetrahedral axes, {perf_counter()-start:.2f} s"
    )


if __name__ == "__main__":
    main()
