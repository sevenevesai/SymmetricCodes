"""Upper bounds for real axial solutions by disjoint nonreal projective boxes."""

from time import perf_counter
from flint import acb, acb_mat, arb, ctx, nmod_mat

from paths import axial, candidates, np
from forms import check


def norm(A):
    return max(sum(map(abs, row)).upper() for row in A.tolist())


def mid(A):
    return acb_mat(A.nrows(), A.ncols(), [z.mid() for z in A.entries()])


def box(c, width):
    radius = arb(0, width)
    return c + acb_mat([[acb(radius, radius)] for _ in c.entries()])


class Map:
    """Homogeneous quadratic rows followed by one or two coordinate projections."""

    def __init__(self, forms, indices):
        d = len(forms[0])
        self.d = d
        self.linear = acb_mat(d, d)
        for i, j in enumerate(indices):
            self.linear[len(forms) + i, j] = 1
        check(len(forms) + len(indices) == d, "square system")
        rows = [
            [a + b for a, b in zip(r, s)] for A in forms for r, s in zip(A, zip(*A))
        ]
        self.op = acb_mat(rows + [[0] * d for _ in range(d * len(indices))])

    def diff(self, x):
        return acb_mat(self.d, self.d, (self.op * x).entries())

    def jac(self, x):
        return self.diff(x) + self.linear

    def residual(self, x, b):
        return (self.diff(x) * x) / 2 + self.linear * x - b


def start(v):
    j = int(np.argmax(abs(v)))
    x = acb_mat([[complex(a)] for a in v / v[j]])
    return x, j


def improve(G, x, b):
    for _ in range(4):
        x = mid(x - G.jac(x).solve(G.residual(x, b)))
    return x


def contraction(G, Y, B, rhs, r):
    """Y and rhs are in powers of the unit disk parameter."""
    d = G.d
    m = len(Y)
    coeff = [acb_mat(d, 1) for _ in range(2 * m - 1)]
    for i, x in enumerate(Y):
        coeff[i] += G.linear * x
        F = G.diff(x)
        for j, y in enumerate(Y):
            coeff[i + j] += (F * y) / 2
    for i, b in enumerate(rhs):
        coeff[i] -= b
    defect = sum(norm(B * v) for v in coeff)
    check(2 * defect < r, ("residual", defect, r))
    distance = r + sum(map(norm, Y[1:]))
    X = box(Y[0], distance)
    J = B * G.jac(X)
    for i in range(d):
        J[i, i] -= 1
    check(2 * norm(J) < 1, ("contraction failed", norm(J)))
    return X


def simple(forms, v):
    x, j = start(v)
    G = Map(forms, [j])
    b = acb_mat(len(v), 1)
    b[len(v) - 1, 0] = 1
    x = improve(G, x, b)
    M = mid(G.jac(x).inv())
    X = contraction(G, [x], M, [b], arb(1) / (1 << 50))
    return j, X.entries()


def missing(forms, v, j):
    """Choose one variable and one equation to omit from the implicit problem."""
    A = np.array(forms, float)
    J = ((A + A.transpose(0, 2, 1)) @ v)[:, np.arange(len(v)) != j]
    J /= np.linalg.norm(J, axis=1)[:, None]
    u, _, w = np.linalg.svd(J)
    return int(np.argmax(abs(u[:, -1]))), int(
        np.delete(np.arange(len(v)), j)[np.argmax(abs(w[-1]))]
    )


def mult(x, A, y):
    return (x.transpose() * A * y)[0, 0]


def triple(forms, v):
    x, j = start(v)
    d = len(v)
    k, g = missing(forms, v, j)
    H = acb_mat(forms[k])
    G = Map(forms[:k] + forms[k + 1 :], [j, g])
    b = acb_mat(d, 1)
    b[d - 2, 0] = 1
    e = acb_mat(d, 1)
    e[d - 1, 0] = 1
    # Improve a proposed inflection point. Only the disk test below matters.
    for step in range(5):
        b[d - 1, 0] = x[g, 0]
        x = improve(G, x, b)
        B = mid(G.jac(x).inv())
        p = B * e
        q = mid(-B * (G.diff(p) * p) / 2)
        u = mid(-B * (G.diff(p) * q))
        if step != 4:
            h2 = mult(x, H + H.transpose(), q) + mult(p, H, p)
            h3 = mult(x, H + H.transpose(), u) + mult(p, H + H.transpose(), q)
            x = mid(x - p * (h2 / (3 * h3)))

    t = arb(1) / (1 << 28)
    Y = [x, p * t, q * t**2, u * t**3]
    rhs = [b, e * t]
    # The inverse maps a uniform error disk into itself.
    r = t**3 / (1 << 10)
    X = contraction(G, Y, B, rhs, r)
    coeff = [acb(0)] * 7
    for a, z in enumerate(Y):
        for i, w in enumerate(Y):
            coeff[a + i] += mult(z, H, w)
    error = norm(X.transpose() * (H + H.transpose())) * r
    rest = error + sum(abs(a) for i, a in enumerate(coeff) if i != 3)
    check(rest < abs(coeff[3]), ("cubic domination", rest, abs(coeff[3])))
    check(1000 * rest < (77 if d == 10 else 39) * abs(coeff[3]), "reported cubic ratio")
    return j, X.entries(), float(rest / abs(coeff[3]))


def separate(boxes):
    """A nonzero minor forbids equality even across two different affine charts."""
    for i, (j, x) in enumerate(boxes):
        check(any(0 not in v.imag for v in x), "could meet real projective space")
        for _, y in boxes[:i]:
            check(
                any(0 not in x[j] * b - y[j] * a for a, b in zip(x, y)),
                "possibly overlapping boxes",
            )


def verify(q):
    forms = axial(q)
    roots, clusters = candidates(q, forms)
    boxes = [simple(forms, v) for v in roots]
    triples = [triple(forms, v) for v in clusters]
    separate(boxes + [(j, x) for j, x, _ in triples])
    count = len(boxes) + 3 * len(triples)
    real = (1 << len(forms)) - count
    check(real == {2: 8, 3: 4}[q], "count")
    print(
        f"order {q}, nonreal {len(boxes)} + 3 x {len(triples)}, largest cubic ratio {max(a for _,_,a in triples):.6g}",
        flush=True,
    )
    return real


def monomials(degree, n):
    if n == 1:
        yield (degree,)
        return
    for i in range(degree + 1):
        for x in monomials(degree - i, n - 1):
            yield (i, *x)


def macaulay(forms):
    """Test spanning in degree n+1 for n variables, over a single prime field."""
    n = len(forms[0])
    ids = {a: i for i, a in enumerate(monomials(n + 1, n))}
    rows = []
    for s in monomials(n - 1, n):
        for F in forms:
            row = [0] * len(ids)
            for i, v in enumerate(F):
                for j, b in enumerate(v):
                    if b:
                        t = list(s)
                        t[i] += 1
                        t[j] += 1
                        row[ids[tuple(t)]] += b
            rows.append(row)
    check(nmod_mat(rows, 65537).rank() == len(ids), "span")
    return len(ids)


def higher():
    count = 0
    for q in range(4, 10):
        for r in range(q):
            if r < (19 - r) % q and len(range(r, 20, q)) >= 3:
                size = macaulay(axial(q, r))
                check(size in (210, 56, 15), "row size")
                count += 1
    check(count == 13, "residue coverage")
    print("full span for 13 higher axial systems")


if __name__ == "__main__":
    ctx.prec = 192
    starttime = perf_counter()
    for q in (2, 3):
        print(f"at most {verify(q)} real projective points", flush=True)
    higher()
    print(f"PASS projective bounds in {perf_counter()-starttime:.2f} s")
