# Replaying the distance-six proof

Run the [three evidence commands](README.md#evidence) from the repository root.
Python 3.13.2 was used. The first two commands use only the standard library.
The optional numerical controls and discovery programs used NumPy 2.1.3 and SciPy 1.15.1.
Use one command at a time. The numerical programs set the BLAS and OpenMP thread counts
to one before importing the libraries.

## Verification

[replay.py](replay.py) checks the three integer lists and then the explicit construction.
All proof checks use exceptions that remain active under `python -O`. The files are inputs
to the proof. Whitespace separates integers. Section 7 of the [paper](paper/main.tex)
defines the order. The scalar file also has one line per length.
The [interval audit](../pi-eight-bound/interval.py) in the companion investigation
checks these same inequalities by recurrence and ball arithmetic.

- [spin.py](spin.py) uses doubled arguments for the Racah factorial formula. Away from that
  interface the symbols `a,b,c,e,k` in the four-copy checker are ordinary integer spins.
  In the three-copy checker and in the intermediate sum in `rotation` the total spin of
  three factors is doubled so that half-integers are included.
- [scalar.py](scalar.py) forms the two arrays of exact rational coefficients for `A`
  and `2B-A`. The first 660 integers give 20 strict separations.
- [three.py](three.py) checks 510 detection multipliers and 2,744 entries of positive
  matrices. It uses signed square roots truncated at 100 binary places, exact products,
  a unit margin and fraction-free leading minors.
- [four.py](four.py) checks 3,882 detection multipliers and 84,917 entries of positive
  matrices. It uses 144 binary places, exact products, a penalty `2^90`, integer flooring
  and the residual bound of Lemma 7.3. All 53 blocks are generated one at a time.
- [upper.py](upper.py) checks the action on all eight columns and the ranks of the two
  four-column tables, derives the equations from all 36 ordered pairs of weights and
  checks elimination. The polynomial checks use exact interpolation or reduction modulo
  the quadratic. In particular the six-site difference is nonzero.
- [reject.py](reject.py) covers invalid input and failed inequalities. A change to a
  certificate can still give a valid separation. Tests target known failures.

## Numerical controls

[controls.py](controls.py) builds Clebsch–Gordan maps by expanding the alternating
determinant times a polarized monomial. It compares swaps, partial reversals and lifted
equations against twirled physical codewords. At lengths 4, 7, 13 and 19 the four-copy
tests use the [distance-family records](../pi-distance/centres.txt). At 28 they use
the formula from Section 9. The three-copy tests use explicit words at 4 and 7 and
also check that changing one sign at 7 violates detection.

## Discovery

The exact verifier reads no numerical matrices. These optional commands print integer
lists on standard output and send search diagnostics to standard error.

```powershell
python pi-six-bound/scalar.py --search
python pi-six-bound/search_three.py
python pi-six-bound/search_four.py --control
python pi-six-bound/search_four.py
```

The scalar program proposes a vector by linear programming and verifies its rounding.
The lifted programs use relaxed Douglas–Rachford iterations between an equality subspace
and a product of shifted positive cones, with an additional detector subspace in the
four-copy search. They round raw dual entries in units of `2^-16` and run the corresponding
integer checks before emitting them. Iteration limits are 1,000 and 1,200 respectively.
Failure to find a separator leaves the case unresolved.

- [search_three.py](search_three.py) removes the sign representation and projects onto
  the row space of the detection equations. The length-26 replay reached step 200 and
  reproduced all 3,254 integers in about 1.5 s including verification.
- [search_four.py](search_four.py) compresses to the half-eigenspace of the alternating
  swap for discovery. The map into the symmetric pair is made isometric by `sqrt(4/3)`.
  The change of basis and this factor are undone before rounding. The length-18
  distance-five control passed at step 150 in 4.6 s. The length-27 search reproduced
  all 88,799 integers at step 500 in 36 s and passed verification in another 33 s.
  Both together used 199 MiB sampled peak.

Different library versions can yield different valid separators. Positive eigenvalues
in the floating-point proposals do not establish any of the exclusions.
