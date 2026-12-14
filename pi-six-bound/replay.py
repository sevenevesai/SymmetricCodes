"""Replay all distance-six certificates using the Python standard library."""

from pathlib import Path
from time import perf_counter

import four
import scalar
import three
import upper


def read(name):
    return Path(__file__).with_name(name).read_text(encoding="ascii")


def replay():
    start = perf_counter()
    scalar.verify_range(read("two.txt").splitlines())
    print(f"PASS n=6..25 two copies after {perf_counter() - start:.3f}s", flush=True)
    three.verify(26, 6, list(map(int, read("three26.txt").split())))
    print(f"PASS n=26 three copies after {perf_counter() - start:.3f}s", flush=True)
    four.verify(27, 6, list(map(int, read("four27.txt").split())))
    print(f"PASS n=27 four copies after {perf_counter() - start:.3f}s", flush=True)
    upper.verify()
    print(f"PASS all distance-six checks in {perf_counter() - start:.3f}s")


if __name__ == "__main__":
    replay()
