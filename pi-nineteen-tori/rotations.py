"""Enclose endpoint rotations and two extra symmetries from real axial codes."""

from math import comb
from flint import acb, acb_mat, arb, arb_mat

from forms import N, S, UNIT, check
from certify import Q, R

# Approximate real unit Dicke amplitudes at weights divisible by three.
TRIPLES = [
    [-34369930, -39996466, -37100016, 43545465, -4829140, 44789350, 43783164],
    [22287559, 48623935, 31206226, -35564581, 49348944, 31161146, 38651963],
]


def kraw(w, j):
    return sum(
        (-1) ** i * comb(w, i) * comb(N - w, j - i)
        for i in range(max(j + w - N, 0), min(w, j) + 1)
    )


def evaluate(series, s):
    value = arb(0)
    for a in reversed(series):
        value = value * s + a
    return value


def predictor(arc, pieces, s, inflate=True):
    e = arb(arc.error[0]) / arc.error[1]
    add = arb(0, 4 * e) if inflate else arb(0)
    r = Q * (2 * pieces) ** 2
    m = arc.start.nrows() // 2
    x = [
        evaluate([v[i, 0] for v in arc.coefficients], s) / r + add for i in range(2 * m)
    ]
    return [acb(x[i], x[i + m]) for i in range(m)]


def near(x, centre):
    check(
        all(abs(a - b) * R * 2 < 1 for a, b in zip(x, centre, strict=True)),
        "outside slice",
    )


def endpoints(curves, pieces):
    """Match three dihedral planes, and obtain an actual tetrahedral generator."""
    ends = [curves[b][2 * q * pieces] for b in (0, 1) for q in (0, 1)]
    centres = [predictor(a, pieces, -1, False) for a in ends]
    points = []
    for a in ends:
        x = predictor(a, pieces, -1)
        check(all(0 in v.imag for v in x), "nonreal endpoint")
        points.append([v.real for v in x])
    for i, j, pre, post, sign in ((0, 2, 0, 1, 1), (0, 1, 1, 1, 1), (3, 3, 1, 0, -1)):
        z = [v * (-1) ** (pre * h) / S[2 * h] for h, v in enumerate(points[i])]
        y = [
            sign
            * S[2 * u]
            * (-1) ** (post * u)
            * sum(kraw(2 * u, 2 * h) * v for h, v in enumerate(z))
            / 512
            for u in range(10)
        ]
        near(y, centres[j])
    # Simple spectrum at the three dihedral endpoints.
    for i, x in enumerate(points):
        V = plane(x)
        row = quadratic(V)
        q = [row[j, j] for j in range(3)]
        if i != 3:
            diag = ((864, 696, 651), (864, 651, 696), (696, 651, 864))[i]
            check(all(abs(1000 * u - v) < 1 for u, v in zip(q, diag)), "spin intervals")
            check(
                all(abs(a - b) * 25 > 1 for j, a in enumerate(q) for b in q[:j]),
                "spectrum",
            )
        else:
            check(all(2 * arb(N + 2) / (3 * N) in a for a in q), "isotropic moment")
            fourth = (
                2
                * sum(
                    comb(N, 2 * i) * (v / S[2 * i]) ** 2 * (N - 4 * i) ** 4
                    for i, v in enumerate(x)
                )
                / N**4
            )
            mean = (
                arb(2) * sum((N - 2 * i) ** 4 for i in range(N + 1)) / ((N + 1) * N**4)
            )
            check(fourth - mean > arb(1) / 100, "no fourth moment gap")
        print("endpoint", i, "diagonal", " ".join(f"{float(a):.8f}" for a in q))


def plane(x):
    z = [acb(0)] * 20
    for i, v in enumerate(x):
        z[2 * i] = acb(v) * arb(comb(N, 2 * i)).sqrt() / S[2 * i]
    return acb_mat([[v, z[N - i].conjugate()] for i, v in enumerate(z)])


def spin():
    S = [acb_mat(N + 1, N + 1) for _ in range(3)]
    for i in range(20):
        S[2][i, i] = arb(N - 2 * i) / N
        if i:
            a = arb(i * (20 - i)).sqrt() / N
            S[0][i - 1, i] = S[0][i, i - 1] = a
            S[1][i - 1, i] = acb(0, -a)
            S[1][i, i - 1] = acb(0, a)
    return S


def quadratic(V, degree=2):
    B = [s * V for s in spin()]
    if degree == 4:
        B = [s * b for s in spin() for b in B]
    T = [[(a.transpose().conjugate() * b).trace().real for b in B] for a in B]
    if degree == 2:
        return arb_mat(T)
    M = arb_mat([sum(T[3 * i : 3 * i + 3], []) for i in range(3)])
    return M * M.transpose()


def axial(k, r, cross=False):
    """Real forms on the first word with the second its signed reversal."""
    A = arb_mat(7, 7)
    for i in range(0, N + 1, 3):
        if not 0 <= i + k <= N:
            continue
        j = N - i - k if cross else i + k
        check(j % 3 == 0, "support")
        c = comb(N - abs(k), min(i, i + k)) * (N - 2 * i - k) ** r
        if cross:
            c *= (-1) ** (i + k)
        A[i // 3, j // 3] = c * (UNIT // (S[i] * S[j]))
    return A


def axis_code(label):
    """Seven quadratic equations in seven real variables, proved on an interval box."""
    A = [
        axial(0, 0),
        axial(0, 1),
        axial(0, 3),
        axial(3, 0),
        axial(1, 0, True),
        axial(1, 2, True),
        axial(-2, 1, True),
    ]

    def val(x):
        return arb_mat(
            [
                [(x.transpose() * a * x)[0, 0] - int(j == 0) * UNIT]
                for j, a in enumerate(A)
            ]
        )

    def diff(x):
        return arb_mat([((a + a.transpose()) * x).entries() for a in A])

    x = arb_mat(
        [
            [arb(v) * S[3 * i] / (100000000 * arb(comb(N, 3 * i)).sqrt())]
            for i, v in enumerate(TRIPLES[label])
        ]
    )
    for _ in range(3):
        x = x - diff(x).solve(val(x))
        x = arb_mat([[a.mid()] for a in x.entries()])
    radius = arb(1) / (1 << 48)
    V = arb_mat([[a + arb(0, radius)] for a in x.entries()])
    M = diff(x).inv()
    D = M * diff(V)
    for j in range(7):
        D[j, j] -= 1
    check(all(sum(map(abs, row)) * 2 < 1 for row in D.tolist()), "axial derivative")
    check(all(2 * abs(v) < radius for v in (M * val(x)).entries()), "axial residual")
    check(abs(V[0, 0] * V[1, 0]) > 0, "axial order")
    return [v / S[3 * j] for j, v in enumerate(V.entries())]


def cube_view(f):
    """Rotate a real axial frame into the even chart and fix both phases."""
    a = acb(0, -1)
    u = arb(2).sqrt() * (acb(1, 1) / 2) ** N
    p = [
        u
        * S[2 * j]
        * sum(kraw(2 * j, 3 * h) * a ** (2 * j + 3 * h) * v for h, v in enumerate(f))
        for j in range(10)
    ]
    w = p[3] / p[2]
    return [
        v * p[2].conjugate() / abs(p[2]) * (w / abs(w)) ** (2 - j)
        for j, v in enumerate(p)
    ]


def d3(curves, pieces, third=None, parts=128):
    cells = []
    for k in (0, 1):
        f = axis_code(k)
        if third is not None:
            y = [v * S[3 * i] * (-1 if k == 0 else 1) for i, v in enumerate(f)]
            near(y, predictor(third[2 * (1 - k) * parts], parts, -1, False))
        x = cube_view(f)
        z = x[4] * acb(0, -1) ** k
        t = z.imag / (z.real + abs(z))
        j = int(float(t) * pieces)
        check(0 <= j < pieces and j < t * pieces < j + 1, "axial parameter")
        if pieces == 256:
            check(j == (47, 87)[k], "axial cell")
        s = 2 * pieces * t - (2 * j + 1)
        near(x, predictor(curves[0][k * pieces + j], pieces, s, False))
        M = quadratic(plane(x))
        check(abs(M[2, 2] - M[0, 0]) + abs(M[2, 2] - M[1, 1]) > 0, "axial spectrum")
        print(f"dihedral order six, quarter {k}, cell {j}, t={float(t):.12f}")
        cells.append((0, k, j))
    return cells


def body_diagonal(y):
    """Carry (1,1,1) to the z axis and take the residue-zero projection."""
    c = ((1 + 1 / arb(3).sqrt()) / 2).sqrt()
    s = ((1 - 1 / arb(3).sqrt()) / 2).sqrt()

    def entry(w, j):
        return sum(
            comb(w, i)
            * comb(N - w, j - i)
            * (-s) ** (w - i)
            * s ** (j - i)
            * c ** (N - w - j + 2 * i)
            for i in range(max(j + w - N, 0), min(w, j) + 1)
        )

    a = acb(0, -1)
    p = [
        sum(entry(3 * i, 2 * j) * a**j * v / S[2 * j] for j, v in enumerate(y))
        for i in range(7)
    ]
    r = sum(comb(N, 3 * j) * abs(v) ** 2 for j, v in enumerate(p)).sqrt()
    check(45 < 100 * r < 47, "projection")
    p = [v * S[3 * j] / r for j, v in enumerate(p)]
    w = p[2] / p[1]
    return [
        v * p[1].conjugate() / abs(p[1]) * (w / abs(w)) ** (1 - j)
        for j, v in enumerate(p)
    ]


def tetrahedron(second, pieces, third, parts):
    x = predictor(second[2 * pieces], pieces, -1)
    y = body_diagonal(x)
    k = 3
    z = y[5] * acb(0, -1) ** k
    t = z.imag / (z.real + abs(z))
    j = 51
    check(j < parts * t < j + 1, "body diagonal location")
    near(y, predictor(third[k * parts + j], parts, 2 * parts * t - (2 * j + 1), False))
    print("body diagonal, quarter 3, cell 51, t", t.str(5))
