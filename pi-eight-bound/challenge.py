"""Check the certificate table and reject known bad inputs using the standard library."""

import lzma
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import fortynine
import replay
from replay import DIRECTORY, check, scalar, three, four


def rejected(function, *args):
    try:
        function(*args)
    except (ValueError, StopIteration, ArithmeticError):
        return 1
    raise AssertionError(f"accepted malformed input in {function.__name__}")


def data(path):
    return [int(t) for t in path.read_text(encoding="ascii").split()]


def entries(n, d=8):
    plus = range(n % 2, n + 1, 2)
    minus = range(1 - n % 2, n, 2)
    tests = 0
    for ell in range(1, 2 * d - 1):
        m = sum(
            p < q or p == q and ell % 2 for p, q in four.pairs(range(d), range(d), ell)
        )
        tests += m * len(four.pairs(plus, minus, ell))
    return tests


def run():
    total = 0
    a = data(DIRECTORY / "two.txt")
    check((len(a), max(map(abs, a))) == (1820, 289905401), "scalar table")
    total += rejected(scalar.verify, 42, 8, [0] * 86)
    total += rejected(scalar.verify, 42, 8, [-1] + [0] * 85)

    for n, k, s, y, u, j in [
        (43, 1450, 11385, 276669273, 65, 22),
        (44, 1486, 12167, 1501847869, 67, 23),
    ]:
        a = data(DIRECTORY / f"three{n}.txt")
        counts = [sum((t - n) % 2 == 0 for t in labels) for _, labels in three.parts(n)]
        count = sum(
            max(0, min(i + j0 + 1, 8) - (j0 - i))
            for i in range(n + 1)
            for j0 in range(i, n + 1)
        )
        check(
            (count, len(a), max(map(abs, a)), sum(t > 0 for t in counts), max(counts))
            == (k, k + s, y, u, j),
            "three table",
        )
        a[k] = -1
        total += rejected(three.verify, n, 8, a)
        total += rejected(three.verify, n, 8, a[: k - 1])

    # The first stored Y value is a diagonal pivot.
    for n, k, s, y, g, j in [
        (45, 20748, 1029227, 654949817, 512, 353),
        (46, 21260, 1146665, 1708777054, 64, 368),
    ]:
        path = DIRECTORY / f"four{n}.txt.xz"
        with lzma.open(path, "rt", encoding="ascii") as f:
            check(
                len(f.readline().split()) == k and int(f.readline()) == g,
                "weight scale",
            )
        a = replay.load_four(path)
        v = range(1 - n % 2, n, 2)
        sizes = [len(four.pairs(v, v, t)) for t in range(2 * n - 1)]
        check(
            (entries(n), len(a), max(map(abs, a)), min(sizes) > 0, max(sizes))
            == (k, k + s, y, True, j),
            "four table",
        )
        check(all(x % g == 0 for x in a[k:]), "Y divisibility")
        a[k] = -1
        total += rejected(four.read, n, 8, a)
        total += rejected(four.read, n, 8, a[: k - 1])
        a[0] = 1 << 40
        total += rejected(four.read, n, 8, a)

    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "bad.xz"
        for scale in [-512, 0, 1 << 40]:
            with lzma.open(path, "wt", encoding="ascii") as f:
                print(1, scale, 1, sep="\n", file=f)
            total += rejected(replay.load_four, path)
    # The wrong imaginary sign cannot pass the small-box test.
    center = fortynine.CENTER
    try:
        fortynine.CENTER = (*center[:-1], -center[-1])
        total += rejected(fortynine.verify)
    finally:
        fortynine.CENTER = center
    return total


if __name__ == "__main__":
    start = perf_counter()
    print(f"PASS table and {run()} rejected inputs, {perf_counter()-start:.3f}s")
