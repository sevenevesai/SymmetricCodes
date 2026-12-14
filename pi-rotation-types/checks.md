# Replaying the rotation certificates

The [manuscript](paper/main.tex) defines regularity on all ordered complex frames.
The finite checks prove occurrence and distinguish connected components. The upper
lists and the obstructions from characters are analytic. Commands, dependencies and
timings are in the [README](README.md#reproduce).

## Occurrence

`starts.txt` supplies one line per witness. The first two fields are the distance and
a coordinate choice. The remaining fields are integers in units of `2^-27`, ordered
by `frames.indices` in real then imaginary parts of the two raw columns, weighted
by square roots of binomial coefficients. The second raw column has the extra factor
of square root three for T and O at even length. The other entries start at zero.
`I` means identity group, `T` and `O` mean tetrahedral and octahedral, and `Cq`
and `Dq` mean cyclic and dihedral. Suffixes distinguish different actions of a
half-turn. For example, `C2a` starts both columns on the even weights.

`discover.py` finds starting points. Its stopping counts are targets chosen for
the search. They do not estimate the number of orbits. It creates a new file
exclusively and its results can depend on the numerical libraries. Give the
resulting file to `replay.py --file path`. The committed inputs let the proof run
without this search. Add `--sample` to either command for one witness per row and
coordinate choice, or append distance arguments to select rows.

`validate.refine` makes four corrections and projects into the requested symmetry.
`frames.check_group` checks the final identities independently. `jacobian.py`
forms integer rows and the seven slice directions. `validate.py` rounds a proposed
inverse to units of `2^-32` and truncates the derivative in units of `2^-48`,
including the full truncation error in the integer bound. Both contraction tests,
the root radius `2^-78`, the larger uniqueness radius `2^-66` and the next-level
comparison are checked without relying on accuracy of the numerical proposals.

`moments.py` uses 128-bit ball arithmetic on the resulting boxes. A moment test
rules out larger stabilizers. The compression of time reversal separates all
listed pairs at each distance. At even length an orientation-sensitive invariant
separates the two orbits in each pair. The trace theorem does this at odd length.
`replay.py` requires the requested counts and strict separation between every two
consecutive intervals. Displayed decimal diagnostics are rounded.

## Separate checks

`audit.py` reuses the refined centres. It tests the unreduced erasure equations
in unit Dicke coordinates on the small boxes, treating bras and kets as independent
in the complexified derivative. An interval right inverse proves surjectivity.
The check also requires a failure one level higher and rejects a doubled column
and a wrong common denominator at every sample. The default checks one per
coordinate choice. With `--all` it verified all 517 inputs and rejected 1034 altered
cases, using 268 MiB. Existence for each input uses `replay.py`.

`tetra.py` is independent of the witness data. It computes the three sectors,
the coprimality tests, then the nested resultants over the rationals. A gcd of
degree 15 excludes nonreal parameters by its coefficient signs. Exactly one
real parameter has the required sign and yields two planes. A separate raw
split on five sites verifies both signs algebraically and one on six sites
certifies failure. No interval isolation of solutions in the full plane space
is used for this upper bound.
