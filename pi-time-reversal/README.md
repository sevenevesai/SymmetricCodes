# Time-reversal symmetric qubit codes of even distance below the conjectured minimum length

Mark T. Short, Independent researcher, [seveneves.ai](https://seveneves.ai).

[Read the 16-page paper](paper/main.pdf) or [its LaTeX source](paper/main.tex).
Version 1.0.0, 2026-12-14, DOI [10.5281/zenodo.25189206](https://doi.org/10.5281/zenodo.25189206).

A symmetric qubit code of length `n` is a two-dimensional subspace of the symmetric subspace
of `n` qubits; its distance is at least `d` when every error on fewer than `d` qubits is
detected. It is then a two-mode code of fixed photon number `n` that corrects `d-1` photon
losses (Lemma 2.4). Bond et al. and Giannisis Manes, Subramanian and Jiang conjectured that
distance `d` needs `n_d = ceil((3d^2+1)/4)` qubits. Time reversal acts on the amplitudes by Hamming weight as
`(Θf)_w = (-1)^w conj(f_{n-w})`. A Kramers code is `span{f, Θf}` with `n` odd; a Θ-real code
is spanned by two vectors fixed by `Θ`, with `n` even.

## Results

- Proved, computer-assisted with interval arithmetic (Theorem 1.1): there are Θ-real codes
  of distance exactly 12, 14, 16 and 18 on 108, 146, 190 and 240 qubits, where `n_d` is 109,
  148, 193 and 244. We know of no earlier code below `n_d` at even distance; arXiv, Zenodo
  and public repositories were searched on 14 December 2026.
- Proved, computer-assisted with interval arithmetic (Theorem 1.2): there are Kramers codes
  of distance exactly 11, 13, ..., 23 on 85, 121, 161, 207, 259, 319 and 383 qubits, where
  `n_d` is 91, 127, ..., 397. Tiwari gave Kramers codes with these parameters first, and one
  of distance 25 on 453 qubits
  ([doi:10.5281/zenodo.24847027](https://doi.org/10.5281/zenodo.24847027), 5 December 2026).
  The certificates here were computed independently of his; the codes themselves were not
  compared with his.
- Proved by hand (Theorem 1.4): a code that is a regular point of the equations of its type
  (the derivative is onto) satisfies `4n >= 3d^2+4` for the equations of arbitrary planes,
  `n >= n*(d)`, the least odd `n >= (3d^2-3d+10)/4`, for a Kramers code of odd distance, and
  `n >= n*(d)`, the least even `n >= (3d^2-d+6)/4`, for a Θ-real code of even distance. The
  Kramers case is Tiwari's count. The codes of Theorems 1.1 and 1.2 sit at `n*(d)` and are
  regular for the Θ-real or Kramers equations. Because they lie below `n_d`, they are not
  regular for the equations of arbitrary planes. These are not lower bounds on the length of
  codes in general: a code may be a singular point or have neither symmetry.
- Proved by hand, given the certificates: near each code of Theorems 1.1 and 1.2 the codes of
  the same type and distance at least `d` form a smooth family of dimension 3 to 6 (8 at the
  further record `(9, 59)`). At `(d, n)` = (11, 85), (19, 259) and (18, 240) the dimension is
  3, so every nearby code of the same type with distance at least `d` is a rotation of the
  certified one.
- Two further certified records: a Kramers code of distance five on 19 qubits and one of
  distance nine on 59 qubits, the length of the earlier codes of He
  ([doi:10.5281/zenodo.24666293](https://doi.org/10.5281/zenodo.24666293)), Tiwari and Zhang.
- Numerical evidence only: searches at `n*(d) - 2` for `d` = 11, 13, 15, 17, 12 and 14 found
  no code, and searches at `n*(d)` for distances 6 to 10 found none
  ([`replay.md`](replay.md#searches)).
- Open: whether codes exist at `n*(d)` for every odd `d >= 11` and even `d >= 12`.

## Status

The existence statements rest on the thirteen records of [`centres.txt`](centres.txt) and on
[`certify.py`](certify.py): exact integer tensors, then a Krawczyk test in 512-bit ball
arithmetic (python-flint) on a cube of radius `2^-160`. Floating point only proposes the
centres and a preconditioner, which enters the test as an exact matrix. The count and the
local structure are proved in the paper. The only review is an independent AI review pass,
which rebuilt the equations with separately written code and repeated the test on five of
the thirteen records; there is no human review and no proof-assistant formalization. The
mathematics, the programs and the text were produced with AI assistance.

## Reproduce

Run from the repository root. [`replay.md`](replay.md) gives the record format, what a `PASS`
proves and the searches. Times are for one logical processor of a desktop at idle priority.

| Command | Supports | Arithmetic | Time | CI |
|---|---|---|---|---|
| `python -O pi-time-reversal/certify.py` | Theorems 1.1 and 1.2 and the regularity of the codes: one `PASS` line per record, then `PASS`, exit 0 | exact integers and 512-bit ball arithmetic | 34 s | yes |
| `python pi-time-reversal/crosscheck.py` | Consistency check, not a proof: the erasure conditions on `d-1` sites hold to `1e-14` and fail on `d` sites, computed without the tensors | floating point, 40 digits | 38 s | yes |
| `python pi-time-reversal/search.py d n` | Proposes records; numerical evidence only | floating point | minutes | no |

Build the paper with `tectonic --keep-logs pi-time-reversal/paper/main.tex`.

## Cite and reuse

The archived record is https://doi.org/10.5281/zenodo.25189206. The paper is CC BY 4.0 and the code is MIT
licensed ([LICENSE](../LICENSE)). The arXiv identifier will be added after submission.

```bibtex
@misc{Short2026PiTimeReversal,
  author = {Short, Mark T.},
  title = {Time-reversal symmetric qubit codes of even distance below the conjectured minimum length},
  year = {2026},
  month = dec,
  version = {1.0.0},
  publisher = {Zenodo},
  doi = {10.5281/zenodo.25189206},
  url = {https://doi.org/10.5281/zenodo.25189206},
  note = {Preprint}
}
```
