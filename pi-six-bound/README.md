# Minimum length of symmetric qubit codes at distance six and bounds at distance eight

Mark T. Short, Independent researcher, [seveneves.ai](https://seveneves.ai).

[Read the 15-page paper](paper/main.pdf) or [its LaTeX source](paper/main.tex).
Version 1.0.0, 2026-12-14, DOI [10.5281/zenodo.25184729](https://doi.org/10.5281/zenodo.25184729).

A symmetric qubit code of length `n` is a two-dimensional subspace of the symmetric subspace
of `n` qubits; its distance is `d` when every error on fewer than `d` qubits is detected.
Equivalently it is a two-mode code of fixed photon number `n` correcting `d-1` losses.

## Results

- Proved, computer-assisted with exact integer certificates (Theorem 1.1): every symmetric
  qubit code of distance at least six has length at least 28. Yu proved this first
  ([doi:10.5281/zenodo.24789043](https://doi.org/10.5281/zenodo.24789043), 3 December 2026);
  this is another proof, with a three-copy test at length 26 and a four-copy test at 27.
- Proved by exact elimination: at length 28 exactly two codes of distance at least six are
  invariant under the rotation group of a cube with fixed axes. They are complex conjugates
  and have distance six.
- Proved, computer-assisted: every symmetric qubit code of distance at least eight has length
  at least 47 (lengths 43 to 46 excluded beyond the scalar bound), and a code of distance
  eight exists at length 49 (a contraction argument in exact rationals).
- Open: whether codes of distance eight exist at 47 or 48, and whether every distance-six
  code at 28 is a rotation of the two octahedral ones.

## Status

The lower bounds rest on the integer lists in this folder and in
[`pi-eight-bound`](../pi-eight-bound/README.md), checked by programs that use only the Python
standard library, and again by a separately written interval verifier. Floating point only
proposed the certificates; no exclusion depends on it. The only review is an independent AI
review pass; there is no human review and no proof-assistant formalization. The mathematics,
the programs and the text were produced with AI assistance.

## Reproduce

Run from the repository root. Each command exits 0 and prints `PASS` for every case.
[`replay.md`](replay.md) and [`pi-eight-bound/replay.md`](../pi-eight-bound/replay.md) give the
file formats and the numerical search that proposed the certificates. Times are for one
logical processor of a desktop at idle priority.

| Command | Supports | Arithmetic | Time | CI |
|---|---|---|---|---|
| `python -O -S pi-six-bound/replay.py` | Distance six: lengths 6 to 25 (two copies), 26 (three), 27 (four) and the algebra at 28 | exact integers and rationals | 25 s | yes |
| `python -O -S pi-six-bound/reject.py` | The distance-six rows of the certificate table; rejects 15 bad inputs | exact | 2 s | yes |
| `python -O pi-six-bound/controls.py` | Control: the lifted tests against physical codewords built from Clebsch-Gordan coefficients | floating point | 31 s | yes |
| `python -O -S pi-eight-bound/replay.py 0 43 44` | Distance eight: lengths 8 to 44 | exact integers | 15 s | yes |
| `python -O -S pi-eight-bound/replay.py` | Distance eight: all lengths 8 to 46 | exact integers | 39 min | no |
| `python -O -S pi-eight-bound/fortynine.py` | The code of distance eight at length 49 | exact rationals | 1 s | yes |
| `python -O -S pi-eight-bound/challenge.py` | Table entries and 16 rejected inputs at distance eight | exact | 2 s | yes |
| `python -O pi-eight-bound/interval.py 0 26 43 44 27` | Independent check of both scalar ranges, the three-copy cases and length 27 | 384-bit ball arithmetic (python-flint) | 15 s | yes |
| `python -O pi-eight-bound/interval.py 45 46` | Independent check of lengths 45 and 46 | ball arithmetic | 21 min | no |

`controls.py` reads the code records of [`pi-distance`](../pi-distance) for its checks at
lengths 4, 7, 13 and 19.

Build the paper with `tectonic --keep-logs pi-six-bound/paper/main.tex`.

## Cite and reuse

The archived record is https://doi.org/10.5281/zenodo.25184729. The paper is CC BY 4.0 and the code is MIT
licensed ([LICENSE](../LICENSE)). The arXiv identifier will be added after submission.

```bibtex
@misc{Short2026PiSixBound,
  author = {Short, Mark T.},
  title = {Minimum length of symmetric qubit codes at distance six and bounds at distance eight},
  year = {2026},
  month = dec,
  version = {1.0.0},
  publisher = {Zenodo},
  doi = {10.5281/zenodo.25184729},
  url = {https://doi.org/10.5281/zenodo.25184729},
  note = {Preprint}
}
```
