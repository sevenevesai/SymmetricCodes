# Rotation stabilizers and disconnected families of symmetric qubit codes

Mark T. Short, Independent researcher, [seveneves.ai](https://seveneves.ai).

[Read the 18-page paper](paper/main.pdf) or [its LaTeX source](paper/main.tex).
Version 1.0.0, 2026-12-14, DOI [10.5281/zenodo.25189663](https://doi.org/10.5281/zenodo.25189663).

A symmetric qubit code of length `n` is a two-dimensional subspace `C` of the symmetric
subspace of `n` qubits; its distance is at least `d` when every error on fewer than `d` qubits
is detected. Simultaneous rotations of all qubits act on such codes through `SO(3)`, and the
rotation stabilizer `H_C` is the group of rotations that map `C` to itself. The paper studies
even `d` at the length `n = 3d^2/4 + 1`, where the number of equations equals the number of
unknowns after removing rotations and changes of basis. A code is a regular point when the
derivative of the defining equations is onto. `C_q` and `D_q` are the cyclic and dihedral
rotation groups, `T` and `O` the rotation groups of a tetrahedron and a cube.

## Results

- Proved by hand, with occurrence computer-assisted in exact integer and interval arithmetic
  (Theorem 1.1): at regular codes of distance at least eight on 49 qubits the stabilizer is,
  up to conjugacy, one of `1, C_2, C_3, C_4, D_2, D_3, D_4, T, O`, and each occurs at distance
  exactly eight. At distance at least ten on 76 qubits the list is these groups with `C_5` and
  `D_5`, and each occurs at distance exactly ten.
- Proved, computer-assisted (Corollary 1.2): the codes of distance at least 6, 8, 10 and 12 on
  28, 49, 76 and 109 qubits form at least 10, 256, 512 and 256 connected components, each one
  rotation orbit. They come in complex conjugate pairs, none contains a code with a real basis,
  and at least 160, 256 and 32 of them (distances 8, 10, 12) have trivial stabilizer. The
  counts are lower bounds.
- Proved by hand (Theorem 1.3): at a regular code of even distance `d` a stabilizing rotation
  of order `q >= 5` has `q | d` and `q <= d/2`; no regular code has a real basis in any rotated
  coordinates; if 4 divides `d`, a regular code and its complex conjugate lie in different
  components.
- Proved by exact elimination over the rationals (Theorem 1.4): at distance at least six on
  28 qubits a fixed tetrahedral group preserves exactly two codes, singular ones included.
  They are the two octahedral codes already known at this length
  ([doi:10.5281/zenodo.25184729](https://doi.org/10.5281/zenodo.25184729), Proposition 9.3,
  by the reduction of Giannisis Manes, Subramanian and Jiang); the new part is that the
  tetrahedral subgroup already forces them.
- Earlier work. Giannisis Manes, Subramanian and Jiang (arXiv:2610.00561) give numerical codes
  with octahedral symmetry at 28, 49 and 76 photons and classify the symmetry of numerically
  optimized codes of at most 25 photons. Tiwari
  ([doi:10.5281/zenodo.24847083](https://doi.org/10.5281/zenodo.24847083), 5 December 2026)
  certifies local families at the odd distances five and seven with stabilizer `D_2` at the
  seed and trivial stabilizer nearby, using the same tools (derivative, quadrupole moments, a
  slice for the rotations). We found no earlier classification of stabilizers or count of
  components at these lengths; arXiv, Zenodo and public repositories were searched on
  14 December 2026.
- Open: codes at singular points for distances eight and ten; whether a rotation of order six
  occurs at distance twelve; the stabilizers `1`, `C_3` and `C_4` at 28 qubits.

## Status

The lists of Theorem 1.1 and all of Theorem 1.3 are proved in the paper from characters of the
derivative. Occurrence and the component counts rest on the 517 starting points of
[`starts.txt`](starts.txt) and on [`replay.py`](replay.py): an integer contraction test on a
slice for each point, then 128-bit ball arithmetic (python-flint) for the moments that exclude
larger stabilizers and separate the orbits. Floating point only proposes the centres and an
approximate inverse; every decision is an integer or ball comparison.
[`audit.py`](audit.py) checks regularity again from the unreduced equations.
[`tetra.py`](tetra.py) is exact rational arithmetic (SymPy). [`checks.md`](checks.md)
describes each step. The only review is an independent AI review pass, which reran every
program in the table below except `discover.py`, and recomputed the stabilizer, the exact
distance, the rank and the separating invariant of all 517 codes with separately written
floating-point code; there is no human review and no proof-assistant formalization. The
mathematics, the programs and the text were produced with AI assistance.

## Reproduce

Run from the repository root; each command exits 0. Times are for one logical processor of a
desktop at idle priority; the time of `audit.py --all` is the sum of four runs, one per distance.

| Command | Supports | Arithmetic | Time | CI |
|---|---|---|---|---|
| `python -O pi-rotation-types/replay.py` | Occurrence in Theorem 1.1 and Corollary 1.2: 517 enclosures, 1034 components, least gap between separating invariants about `2.73e-7` | exact integers and 128-bit ball arithmetic | 156 s | yes |
| `python -O pi-rotation-types/replay.py --sample` | The same for one code per row of the table of stabilizers: 36 enclosures, 72 components | the same | 10 s | no |
| `python -O pi-rotation-types/audit.py` | Regularity from the unreduced equations at 36 codes: ranks 109, 193, 301 and 433; rejects 72 altered inputs | ball arithmetic | 30 s | yes |
| `python -O pi-rotation-types/audit.py --all` | The same at all 517 codes; rejects 1034 altered inputs | ball arithmetic | 8 min | no |
| `python -O pi-rotation-types/tetra.py` | Theorem 1.4: the eliminant of degree 15, one admissible parameter, two planes, and the polynomials printed in the paper | exact rationals (SymPy) | 1 s | yes |
| `python -O pi-rotation-types/discover.py new.txt` | Optional: searches for starting points again; numerical | floating point | 26 min | no |

Build the paper with `tectonic --keep-logs pi-rotation-types/paper/main.tex`.

## Cite and reuse

The archived record is https://doi.org/10.5281/zenodo.25189663. The paper is CC BY 4.0 and the code is MIT
licensed ([LICENSE](../LICENSE)). The arXiv identifier will be added after submission.

```bibtex
@misc{Short2026PiRotationTypes,
  author = {Short, Mark T.},
  title = {Rotation stabilizers and disconnected families of symmetric qubit codes},
  year = {2026},
  month = dec,
  version = {1.0.0},
  publisher = {Zenodo},
  doi = {10.5281/zenodo.25189663},
  url = {https://doi.org/10.5281/zenodo.25189663},
  note = {Preprint}
}
```
