"""Replay the distance-eight exclusions with the distance-six separation criteria."""

from argparse import ArgumentParser
import lzma
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(1, str(Path(__file__).resolve().parents[1] / "pi-six-bound"))
import four
import scalar
import three
from spin import check

DIRECTORY = Path(__file__).resolve().parent


def load_four(path):
    # The first row contains the detection multipliers. The second gives
    # a common positive integer factor for all subsequent Y entries.
    with lzma.open(path, "rt", encoding="ascii") as f:
        data = list(map(int, f.readline().split()))
        factor = int(f.readline())
        check(1 <= factor < 1 << 40, "Y scale")
        for line in f:
            data.extend(factor * int(item) for item in line.split())
    return data


def part(n, directory=DIRECTORY):
    if n == 0:
        rows = (directory / "two.txt").read_text(encoding="ascii").splitlines()
        for k, row in zip(range(8, 43), rows, strict=True):
            scalar.verify(k, 8, list(map(int, row.split())))
        return "8..42"
    if n in [43, 44]:
        text = (directory / f"three{n}.txt").read_text(encoding="ascii")
        three.verify(n, 8, list(map(int, text.split())))
    else:
        data = load_four(directory / f"four{n}.txt.xz")
        four.verify(n, 8, data)
    return str(n)


if __name__ == "__main__":
    lengths = [0, 43, 44, 45, 46]
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--from", dest="directory", type=Path, default=DIRECTORY)
    parser.add_argument(
        "lengths",
        nargs="*",
        type=int,
        help="select 0 for 8 through 42 or an individual larger length",
    )
    args = parser.parse_args()
    requested = args.lengths or lengths
    for n in requested:
        check(n in lengths, f"expected one of {lengths}")
        start = perf_counter()
        span = part(n, args.directory)
        print(
            f"PASS n={span} distance eight excluded, {perf_counter() - start:.3f}s",
            flush=True,
        )
