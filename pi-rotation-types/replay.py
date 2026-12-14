"""Verify the orbit counts from short starting points. Use --sample for one per symmetry."""

import argparse
from collections import Counter
from pathlib import Path
from time import perf_counter

from frames import indices
from jacobian import require
from moments import classify
from validate import refine, validate

TARGETS = {
    6: dict(O=1, D4=1, D3=1, D2a=1, C2=1),
    8: dict(O=2, T=1, D4=2, C4=2, D3=2, C3=5, D2=8, C2=26, I=80),
    10: dict(
        O=4,
        T=1,
        D5=6,
        C5=3,
        D4=8,
        C4=6,
        D3=20,
        C3=18,
        D2a=16,
        D2b=10,
        C2a=16,
        C2=20,
        I=128,
    ),
    12: dict(O=4, T=8, D4=16, C4=16, D3=16, C3=16, D2=20, C2=16, I=16),
}


def expand(d, group, values):
    n = 3 * d * d // 4 + 1
    ids = indices(n, group)
    require(len(ids) == len(values), "missing seed entries")
    seed = [0] * (4 * (n + 1))
    for i, x in zip(ids, values):
        seed[i] = x
    return seed


def cases(path, distances, sample=False):
    found = Counter()
    for line in path.read_text(encoding="ascii").splitlines():
        key, group, *values = line.split()
        d = int(key)
        require(d in TARGETS and group in TARGETS[d], "unrecognized orbit")
        if d not in distances or (sample and found[d, group]):
            continue
        found[d, group] += 1
        yield d, group, expand(d, group, list(map(int, values)))
    for d in distances:
        for group, count in TARGETS[d].items():
            require(
                found[d, group] == (1 if sample else count),
                f"wrong count for {d} {group}",
            )


def run(path, distances, sample):
    start = perf_counter()
    signatures = {d: [] for d in distances}
    worst = [0.0, 0.0, 1 << 200]
    total = 0
    for d, group, seed in cases(path, distances, sample):
        x, U = refine(d, group, seed)
        defect, residual, margin = validate(d, group, x, U)
        worst = [max(worst[0], defect), max(worst[1], residual), min(worst[2], margin)]
        signatures[d].append(classify(d, group, x, U))
        total += 1
        if total % 50 == 0:
            print(
                f"{total} centres certified, {perf_counter()-start:.1f} s", flush=True
            )
    for d in distances:
        values = sorted(signatures[d], key=float)
        gaps = [b - a for a, b in zip(values, values[1:])]
        require(all(g > 0 for g in gaps), f"overlapping orbit invariants at {d}")
        print(f"d={d} orbits {2*len(values)}, signature gap {min(map(float,gaps)):.6g}")
    print(
        "derivative %.6g, scaled residual %.6g, next-level ratio at least %d"
        % tuple(worst)
    )
    print(
        f"PASS {total} enclosures, {2*total} components in {perf_counter()-start:.2f} s"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--file", type=Path, default=Path(__file__).with_name("starts.txt"))
    p.add_argument("distances", nargs="*", type=int)
    p.add_argument("--sample", action="store_true")
    args = p.parse_args()
    run(args.file, args.distances or list(TARGETS), args.sample)
