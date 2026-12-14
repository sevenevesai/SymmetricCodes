"""Locate all possible extra rotations in the two phase intervals."""

from math import comb
from time import perf_counter

from flint import arb, ctx, fmpz_poly

from certify import Q, verify
from forms import N, S, UNIT, check
from rotations import d3, endpoints, evaluate, plane, predictor, quadratic


def rows():
    """Coefficients of a, b and c multiplied by n^2 UNIT."""
    A, B, C = [], [], []
    for i in range(10):
        w = 3 * comb(N, 2 * i) * (N - 4 * i) ** 2 * (UNIT // S[2 * i] ** 2)
        A.extend(((i, i, w), (10 + i, 10 + i, w)))
        if i < 9:
            w = (
                4
                * N
                * (N - 1)
                * comb(N - 2, 2 * i)
                * (UNIT // (S[2 * i] * S[2 * i + 2]))
            )
            B.extend(((i, i + 1, w), (10 + i, 11 + i, w)))
            C.extend(((i, 11 + i, w), (10 + i, i + 1, -w)))
    return A, B, C


def enclosures(arc, pieces):
    """Polynomials on the predictor, plus errors for the true solution and derivative."""
    den = Q * (2 * pieces) ** 2
    X = [fmpz_poly([v[i, 0] for v in arc.coefficients]) for i in range(20)]
    e = arb(arc.error[0]) / arc.error[1]
    d = 4 * e
    h = 100 * e
    r = [arb(sum(map(abs, x.coeffs()))) / den for x in X]
    t = [arb(sum(map(abs, x.derivative().coeffs()))) / den for x in X]
    out = []
    for i, row in enumerate(rows()):
        g = sum(w * X[a] * X[b] for a, b, w in row)
        if i == 0:
            g -= N * (N + 2) * UNIT * den**2
        scale = arb(N * N * UNIT)
        v = sum(abs(w) * d * (r[a] + r[b] + d) for a, b, w in row) / scale
        u = (
            sum(
                abs(w) * (h * (r[a] + r[b] + 2 * d) + d * (t[a] + t[b]))
                for a, b, w in row
            )
            / scale
        )
        out.append(
            (
                [arb(c) / (scale * den**2) for c in g.coeffs()],
                [arb(c) / (scale * den**2) for c in g.derivative().coeffs()],
                arb(0, v),
                arb(0, u),
            )
        )

    def values(s):
        return [(evaluate(y, s) + v, evaluate(dy, s) + u) for y, dy, v, u in out]

    return values


def delta(values, s):
    (a, p), (b, q), (c, r) = values(s)
    return a * a - b * b - c * c, 2 * (a * p - b * q - c * r)


def excludes(values, mid=0, steps=1):
    """Tree of dyadic closed intervals covering [-1,1]."""
    x = arb(mid) / steps
    r = arb(1) / steps
    if abs(delta(values, x + arb(0, r))[0]) > 0:
        return 1
    check(steps < 1024, ("unresolved interval", mid, steps))
    return excludes(values, 2 * mid - 1, 2 * steps) + excludes(
        values, 2 * mid + 1, 2 * steps
    )


def spurious(a, pieces, j, guess, values):
    t = arb(guess) / 10**9
    for radius in (1, 5, 20, 100, 500):
        r = arb(radius) / 10**9
        s = 2 * pieces * t - (2 * j + 1)
        w = 2 * pieces * r
        check(abs(s) + w < 1, "crossing location")
        if delta(values, s - w)[0] * delta(values, s + w)[0] < 0:
            x = predictor(a, pieces, s + arb(0, w))
            M = quadratic(plane(x), 4)
            test = (M[2, 2] - M[0, 0]) * (M[2, 2] - M[1, 1]) - M[0, 1] ** 2
            check(abs(test) > 0, ("quartic comparison", guess, radius, test))
            print(
                "spurious",
                guess,
                "radius",
                radius,
                "in units 1e-9, quartic comparison",
                test.str(7),
            )
            return
    raise ArithmeticError(("crossing bracket", guess, delta(values, s)))


def scan(curves, pieces):
    good = d3(curves, pieces)
    bad = {(0, 1, 11): 45944618, (1, 1, 32): 127476023}
    seen = []
    count = 0
    for b in range(2):
        for i, a in enumerate(curves[b][: 2 * pieces]):
            k, j = divmod(i, pieces)
            key = (b, k, j)
            values = enclosures(a, pieces)
            domain = arb(0, 1)
            if key == (1, 1, pieces - 1):
                # The endpoint has scalar Q by the proven tetrahedral action.
                (_, p), _, (_, r) = values(domain)
                check(abs(r) > abs(p), ("tangent", key, p, r))
            elif key in good or key in bad:
                check(abs(delta(values, domain)[1]) > 0, ("derivative", key))
                check(delta(values, -1)[0] * delta(values, 1)[0] < 0, ("signs", key))
                seen.append(key)
                if key in bad:
                    spurious(a, pieces, j, bad[key], values)
            else:
                try:
                    count += excludes(values)
                except ArithmeticError as e:
                    raise ArithmeticError((key, delta(values, domain))) from e
    check(set(seen) == set(good + list(bad)), "missing candidate")
    print(f"excluded {count} subintervals, isolated {len(seen)} simple crossings")


if __name__ == "__main__":
    start = perf_counter()
    ctx.prec = 160
    pieces = 256
    curves = [verify(which, pieces) for which in (0, 1)]
    endpoints(curves, pieces)
    scan(curves, pieces)
    print(
        f"PASS stabilizers and rotation identifications in {perf_counter()-start:.2f} s"
    )
