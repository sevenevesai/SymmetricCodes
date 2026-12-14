"""Check the distance-six certificate table, then run negative controls for the exact
checkers, including a failed full dual at each level."""

from pathlib import Path
from time import perf_counter
import scalar
import three
import four
import upper
from spin import check


def rejected(function, *args):
    try:
        function(*args)
    except (ValueError, StopIteration):
        return 1
    raise AssertionError(
        f"accepted invalid input in {function.__module__}.{function.__name__}"
    )


def integers(name):
    return list(
        map(int, Path(__file__).with_name(name).read_text(encoding="ascii").split())
    )


def table():
    """Check the distance-six rows of the certificate table in the manuscript."""
    a = integers("two.txt")
    check((len(a), max(map(abs, a))) == (660, 131241829), "scalar table")

    n, d = 26, 6
    a = integers("three26.txt")
    counts = [sum((t - n) % 2 == 0 for t in labels) for _, labels in three.parts(n)]
    weights = sum(
        max(0, min(i + j + 1, d) - (j - i)) for i in range(n + 1) for j in range(i, n + 1)
    )
    check(
        (weights, len(a), max(map(abs, a)), sum(t > 0 for t in counts), max(counts))
        == (510, 510 + 2744, 202839092, 39, 14),
        "three table",
    )

    n = 27
    a = integers("four27.txt")
    plus = range(n % 2, n + 1, 2)
    minus = range(1 - n % 2, n, 2)
    weights = sum(
        sum(p < q or p == q and ell % 2 for p, q in four.pairs(range(d), range(d), ell))
        * len(four.pairs(plus, minus, ell))
        for ell in range(1, 2 * d - 1)
    )
    sizes = [len(four.pairs(minus, minus, k)) for k in range(2 * n - 1)]
    check(
        (weights, len(a), max(map(abs, a)), len(sizes), min(sizes) > 0, max(sizes))
        == (3882, 3882 + 84917, 312408781, 53, True, 131),
        "four table",
    )


def test():
    tests = 0
    two = Path(__file__).with_name("two.txt").read_text(encoding="ascii").splitlines()
    tests += rejected(scalar.verify_range, two[:-1])
    tests += rejected(scalar.verify, 25, 6, [0] * 52)
    tests += rejected(scalar.verify, 25, 6, [-1] + [0] * 51)
    z = integers("three26.txt")
    tests += rejected(three.verify, 26, 6, [0] * 510 + z[510:])
    tests += rejected(three.verify, 26, 6, z[:-1])
    tests += rejected(three.verify, 26, 6, z + [0])
    tests += rejected(three.verify, 26, 6, [1 << 40] + z[1:])
    w = integers("four27.txt")
    tests += rejected(four.verify, 27, 6, [0] * 3882 + w[3882:], False)
    tests += rejected(four.read, 27, 6, w[:3882] + [-1] + w[3883:])
    tests += rejected(four.read, 27, 6, w[:1500])
    tests += rejected(four.positive, [[1, 2], [2, 1]], 0)
    tests += rejected(four.positive, [[1, 0], [1, 1]], 0)
    tests += rejected(four.positive, [[3, 1], [1, 3]], 2)
    F, G, a, b = upper.columns()
    F[2][1] += 1
    tests += rejected(upper.action, F, G, a, b)
    tests += rejected(upper.equations, F, G)
    return tests


if __name__ == "__main__":
    start = perf_counter()
    table()
    print(f"PASS table and rejected {test()} invalid inputs in {perf_counter() - start:.3f}s")
