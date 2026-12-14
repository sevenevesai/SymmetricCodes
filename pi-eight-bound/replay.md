# Replaying the distance-eight proof

Keep this directory next to [pi-six-bound](../pi-six-bound/README.md).
The [manuscript](../pi-six-bound/paper/main.tex) covers both. Commands in the
[README](README.md#evidence) run from the repository root and exit nonzero on any
failed inequality. The checks remain active under `python -O`.

## Primary verification

The exclusions use the [integer checks](../pi-six-bound/replay.md#verification)
with Python 3.13.2 and no packages. The five lists are the separating forms used
in the proof. Within each list Section 7 defines the order of the integer entries.
In the last two files decompress with XZ. Line one contains the detection weights.
Line two is a common factor. Multiply every integer on subsequent lines by that
factor to obtain the independent entries of the positive blocks. The other three
files need only whitespace splitting, with one line per length in the first.

| Selector | Lengths | Input | Weights | Independent block entries | Factor | Wall (s) |
|---|---|---|---:|---:|---:|---:|
| 0 | 8–42 | [two.txt](two.txt) | 1820 | 0 | 1 | 0.8 |
| 43 | 43 | [three43.txt](three43.txt) | 1450 | 11385 | 1 | 10.7 |
| 44 | 44 | [three44.txt](three44.txt) | 1486 | 12167 | 1 | 11.3 |
| 45 | 45 | [four45.txt.xz](four45.txt.xz) | 20748 | 1029227 | 512 | 1047 |
| 46 | 46 | [four46.txt.xz](four46.txt.xz) | 21260 | 1146665 | 64 | 1270 |

For a shorter check, `python -O -S pi-eight-bound/replay.py 0 43 44`
exits 0 after checking through 44. Each of the two larger tests prints a marker
every ten blocks. Lengths below eight are impossible by detection on the full code.

[fortynine.py](fortynine.py) uses the center in Section 10 and all string equations.
Its rational calculation gives residual `0.359466` rounded, derivative bound below
`4.85e-11` and a ratio above `3.48e11` for a nonzero eight-site difference.
[challenge.py](challenge.py) checks sizes and maxima and exercises failures of the
coefficient signs, data formats, pivots, size bounds and construction.

## Independent interval verification

[interval.py](interval.py) imports no module from either investigation. It uses
python-flint 0.7.1 with 384-bit balls, one FLINT thread and NumPy 2.1.3. These
commands together cover all the exclusions.

```powershell
python -O pi-eight-bound/interval.py 0 26 43 44 27
python -O pi-eight-bound/interval.py 45 46
```

The first command covers both scalar ranges, all three-copy cases and the smallest
four-copy case in 36.5 s. The second took 589 s and 666 s for the two harder cases.

- The recurrence for the weighted `6j` rows follows from
  [DLMF 34.5.11](https://dlmf.nist.gov/34.5.E11), with the Casimirs multiplied
  by four in doubled spin indices. Start at maximum column spin. A saturated
  triangle leaves a single term in [DLMF 34.4.2](https://dlmf.nist.gov/34.4.E2),
  fixing the sign. Use [orthogonality](https://dlmf.nist.gov/34.5.E14) for unit norm.
- For three copies the reversal is evaluated directly, with sign `(-1)^n` from the
  phase `4b+2c+2e` in the proof of Lemma 3.1 when `b=e=n/2` and `c` is integral.
  For four copies the program groups the partial reversal by external spins before
  forming the test matrices.
- To reduce the scale of the four-copy penalty, first take the congruence with
  `(4/3)M(M+I)+2^(-32)I` for the matrix `M` of Section 6. This is the identity
  plus a small shift on the desired half-eigenspace. For each positivity test use
  a floating-point inverse Cholesky factor as a further congruence. Prove strict
  positive row dominance in ball arithmetic. For any real symmetric matrix a
  positive definite square congruence implies positive definiteness of the matrix
  itself, since such a congruence must have full rank. Rounding a proposed factor
  can make the test inconclusive.

## Discovery

The optional search adds SciPy 1.15.1. Write to a new directory outside the
repository. Existing files are protected by exclusive creation. Use one process
at a time and verify the resulting proposals before relying on them.

```powershell
$out = Join-Path $env:TEMP ([guid]::NewGuid().ToString())
foreach ($n in 0,43,44,45,46) {
    python pi-eight-bound/search.py $out $n
    if ($LASTEXITCODE) { throw "proposal failed at $n" }
}
python -O -S pi-eight-bound/replay.py --from $out
```

The [distance-six search](../pi-six-bound/replay.md#discovery) supplies the base
algorithms. For three copies the separators appeared at steps 200 and 1,100 for
43 and 44. For four copies [compact.py](compact.py) stores one matrix per orbit of
the external spins under transposition, exchanging both pairs and reversal. It
constructs each matrix by a tridiagonal symmetric eigensolve, fixing signs at
the largest coordinates with the Racah formula. The script alone tests spins
zero through six against the direct formula, maximum discrepancy `2.56e-15` or
less. At length 27 the compact representation uses 958,713 coefficients against
6,037,864 and reproduces all 88,799 integers in the control certificate.

At 45 and 46 the searches reached steps 650 and 1,550 in about 454 and 1,028 CPU
seconds respectively. Peak memory was below 1.2 GiB. Rounding block entries to
multiples of the common factor reduces the storage cost. Exact verification
checks the new lists. A separate regeneration reproduced all 2,246,210 stored
integers in the five lists, counting the two scale factors. Solver convergence
and floating-point margins play no role in the proof.

Use `python pi-eight-bound/search.py --probe-three 45` or replace
45 by 46 to try 800 three-copy steps. The option `--probe-four 47` tries 3,200
four-copy steps. Failure raises `no separating vector found`. The 48 option
supports a further experiment.
