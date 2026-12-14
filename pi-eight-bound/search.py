"""Regenerate distance-eight proposals in a new directory. Certify with replay.py."""

from argparse import ArgumentParser
from itertools import product
from pathlib import Path
import lzma
from time import perf_counter

import compact
import search_three
import search_four
from spin import check
import scalar
import four


def count(n, d=8):
    plus = range(n % 2, n + 1, 2)
    minus = range((n - 1) % 2, n, 2)
    return sum(
        len(four.pairs(plus, minus, k))
        * sum(
            (p < q or p == q and k % 2 == 1) and abs(p - q) <= k <= p + q
            for p, q in product(range(d), repeat=2)
        )
        for k in range(1, 2 * d - 1)
    )


def pack(path, n, data, factor):
    # Quantization produces a different candidate. Only exact verification
    # decides if the new list is still a valid separation.
    k = count(n)
    check(factor >= 1, "weight scale")
    with lzma.open(path, "xt", encoding="ascii", newline="\n", preset=2) as f:
        print(*data[:k], file=f)
        print(factor, file=f)
        for start in range(k, len(data), 32):
            print(
                *((x + factor // 2) // factor for x in data[start : start + 32]), file=f
            )


def probe(n, copies):
    if copies == 3:
        search_three.solve(n, 8, iters=800)
    else:
        search_four.solve(n, 8, 3200, alpha=1.7, prepare=compact.prepare)
    print("A new numerical candidate would need exact verification.")


def regenerate(path, n):
    if n == 0:
        with (path / "two.txt").open("x", encoding="ascii", newline="\n") as f:
            for k in range(8, 43):
                print(*scalar.propose(k, 8), file=f)
    elif n in [43, 44]:
        rows = search_three.quantize(n, *search_three.solve(n, 8, iters=1800))
        with (path / f"three{n}.txt").open("x", encoding="ascii", newline="\n") as f:
            for row in rows:
                print(*row, file=f)
    else:
        step = {45: 512, 46: 64}[n]
        data = search_four.solve(n, 8, 3000, alpha=1.7, prepare=compact.prepare)
        pack(path / f"four{n}.txt.xz", n, data, step)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", help="new output directory")
    parser.add_argument(
        "length",
        type=int,
        choices=(0, 43, 44, 45, 46),
        nargs="?",
        help="0 selects the scalar range",
    )
    parser.add_argument("--probe-three", type=int, choices=(45, 46))
    parser.add_argument("--probe-four", type=int, choices=(47, 48))
    args = parser.parse_args()
    if args.probe_three or args.probe_four:
        check(
            not (args.probe_three and args.probe_four) and args.directory is None,
            "select one probe",
        )
        probe(args.probe_three or args.probe_four, 3 if args.probe_three else 4)
    else:
        if args.directory is None or args.length is None:
            parser.error("supply an output directory and a length")
        args.directory.mkdir(exist_ok=True)
        start = perf_counter()
        regenerate(args.directory, args.length)
        print(
            f"proposal written in {perf_counter() - start:.3f}s. Verify with replay.py."
        )
