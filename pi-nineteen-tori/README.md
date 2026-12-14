# A tetrahedral graph and real tori of nineteen-qubit codes

Mark T. Short, Independent researcher, [seveneves.ai](https://seveneves.ai).

[Read the 21-page paper](paper/main.pdf) or [its LaTeX source](paper/main.tex).
Version 1.0.0, 2026-12-14, DOI [10.5281/zenodo.25190829](https://doi.org/10.5281/zenodo.25190829).

A symmetric qubit code of length `n` is a two-dimensional subspace of the symmetric subspace
of `n` qubits. The paper takes `n = 19` and distance at least five, so that the code corrects
two errors; Zhang reports that no shorter length allows this
([doi:10.5281/zenodo.24191305](https://doi.org/10.5281/zenodo.24191305)), and the paper does
not use that bound. Simultaneous
rotations of all qubits act on these codes through `SO(3)`; the stabilizer of a code is the
group of rotations that map it to itself, and a class is a code up to rotation. Time reversal
acts on the amplitudes by weight as `(Θf)_i = (-1)^i conj(f_{19-i})`. `C_q` and `D_q` are the
cyclic and dihedral rotation groups and `T` is the rotation group of a tetrahedron.

## Results

- Proved, computer-assisted with integer and interval arithmetic (Theorem 1.1): among the
  classes with nontrivial stabilizer, one connected component is the complete graph on four
  vertices, with stabilizers `D_2`, `D_3`, `D_3` and `T`. The two edges from the tetrahedral
  vertex to the `D_3` vertices have stabilizer `C_3`, the other four have `C_2`. Every code on
  the graph has distance exactly five. Near the graph the codes of distance at least five form
  a smooth manifold of real dimension six, all of them invariant under time reversal, and the
  quotient by rotations is a three-manifold.
- Earlier work on Theorem 1.1. The `D_2` vertex is the code of Aydin, Alekseyev and Barg
  (Quantum 8, 1321). Near that code Tiwari proved the local statements first
  ([doi:10.5281/zenodo.24847083](https://doi.org/10.5281/zenodo.24847083), 5 December 2026,
  Section 3): dimension six, time reversal forced, stabilizer `D_2`, quotient `R^3/D_2`, by
  the same split of the derivative and the same quadrupole test. A 19-qubit code with
  tetrahedral symmetry was constructed numerically by Giannisis Manes, Subramanian and Jiang
  (arXiv:2610.00561) and certified by Zhang (11 December 2026). The `D_3` vertices, the
  edges, the statement that the graph is a whole component and the extension of the local
  description to the whole graph were not found in earlier work; arXiv, Zenodo and public
  repositories were searched on 14 December 2026.
- Proved, computer-assisted (Theorem 1.2): the four vertices are all the classes that are
  invariant under time reversal and have noncyclic stabilizer; every other code of distance at
  least five that is invariant under time reversal has stabilizer `1`, `C_2` or `C_3`. The
  proof counts the projective solutions of the axial equations, including non-simple ones.
- Proved, computer-assisted (Corollary 1.3): before dividing by rotations, two connected
  components of the real codes are two-tori, and their ordered real frames form four
  three-tori. Every such frame `(f, g)` satisfies `g_i = ±(-1)^i f_{19-i}`. This confirms the
  signed relation and the frame dimension conjectured by Bond et al. (arXiv:2603.10981,
  Conjectures 3.2 and 3.3) on these components only.
- Open: whether there are further components of real codes; whether the classes with
  nontrivial stabilizer are connected; the classes with cyclic stabilizer away from the graph.

## Status

The statements rest on [`graph.py`](graph.py), which starts from ten or seven approximate
real amplitudes and checks 2560 parameter intervals: a contraction test with integer
coefficients encloses each arc of solutions, and ball arithmetic (python-flint) checks the
junctions, the two ranks 31 and 39 of the derivative, the vertex matches and the projective
counts. Floating point only proposes the predictors and approximate inverses.
[`audit.py`](audit.py) compares the equations used with the raw erasure conditions.
[`checks.md`](checks.md) describes each step. The only review is an independent AI review
pass, which reran every program in the table below and recomputed the three families, the
stabilizers, the ranks and the root counts with separately written floating-point code;
there is no human review and no proof-assistant formalization. The mathematics, the programs
and the text were produced with AI assistance.

## Reproduce

Run from the repository root; each command exits 0 and prints `PASS`. Times are for one
logical processor of a desktop at idle priority.

| Command | Supports | Arithmetic | Time | CI |
|---|---|---|---|---|
| `python -O pi-nineteen-tori/graph.py` | Theorems 1.1 and 1.2 and Corollary 1.3: 2560 intervals with all joins, rank 70 on the three families, the vertex matches and the projective counts | exact integers and ball arithmetic | 68 s | yes |
| `python -O pi-nineteen-tori/projective.py` | The counts of Theorem 1.2 alone: 432 simple boxes and 24 triple counts, then 54 and 2, and full rank of 13 higher-order systems | ball arithmetic and ranks modulo 65537 | 2 s | no |
| `python -O pi-nineteen-tori/audit.py` | Control: 24 rational row spans against direct erasure data, with 24 negative controls | exact rationals | 1 s | yes |
| `python -O pi-nineteen-tori/crossings.py` | Independent check with spin moments that the two half-turn families have no further dihedral point | ball arithmetic | 21 s | yes |

Build the paper with `tectonic --keep-logs pi-nineteen-tori/paper/main.tex`.

## Cite and reuse

The archived record is https://doi.org/10.5281/zenodo.25190829. The paper is CC BY 4.0 and the code is MIT
licensed ([LICENSE](../LICENSE)). The arXiv identifier will be added after submission.

```bibtex
@misc{Short2026PiNineteenTori,
  author = {Short, Mark T.},
  title = {A tetrahedral graph and real tori of nineteen-qubit codes},
  year = {2026},
  month = dec,
  version = {1.0.0},
  publisher = {Zenodo},
  doi = {10.5281/zenodo.25190829},
  url = {https://doi.org/10.5281/zenodo.25190829},
  note = {Preprint}
}
```
