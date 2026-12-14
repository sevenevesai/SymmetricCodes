# Verifying the graph

The [main replay](README.md#reproduce) starts from ten or seven approximate real amplitudes.
It computes the enclosures and the projective witnesses on demand. The search tolerances and
printed decimal diagnostics carry no proof obligation. Each strict inequality is tested on
integers or on outward balls. A numerical proposal can fail on a different platform. A
failed replay establishes no bound.

## Components and junctions

- `forms.py` implements the signed-shift tests on amplitudes per bit string. The first
  two paths use the half-turn chart with a conjugate reversed partner. The third uses
  weights divisible by three and a signed conjugate reversal. The latter is equivalent
  up to a common sign on the partner for the even first words of the first two paths.
- `predict.py` follows five nodes per interval and rounds the quartic predictor to units
  of `2^-46`. `certify.py` forms the polynomial residual and derivative with integers.
  It multiplies by a proposed inverse before summing absolute coefficients, retaining
  cancellations valid for the whole interval. The tests in the manuscript also check
  nonzero entries, positive gauges, the next distance, joins and windings. Running
  `certify.py` alone checks the real tori.
- `rotations.py` compares an actual rotated endpoint to the next predictor in the target
  chart. Its interval must fit inside the target uniqueness box. The order-three points
  use an additional seven-variable solve before matching both charts. The tetrahedral
  point uses a rotation sending a body diagonal to the marked axis.
- `ambient.py` forms the derivatives in all 80 real frame variables, split into the two
  signs of time reversal. The rank tests use the certified error in every true arc.
  The two signs have disjoint output rows. Their ranks 31 and 39 leave dimension 10
  before removing basis changes.
- `audit.py` independently forms the raw four- and five-site split coefficients. It
  compares rational row spans, including the derivative rows as bilinear polynomials.
  In the real frame problem it checks directly that the 24 mixed rows belong to the
  full 41-row span. Negative controls require detection of an added constant or loss
  of a necessary row. An arbitrary coefficient change can leave the row span unchanged.

## Counting the noncyclic classes

`paths.py` proposes nonreal points in projective space by tracking solutions from a
rotated diagonal system of quadrics. It works in complexified real variables without
conjugation. `projective.py` verifies all proposals anew. Dropping one equation and
treating one coordinate as a disk parameter handles a cluster. After three Taylor
coefficients of the implicit solution, the missing equation must satisfy a strict
cubic comparison on the boundary. The data certify a count of three under generic
perturbation, with no assumption that the centre is a triple root. Tests on projective
minors keep every box separate. The proof in Sections 10 and 11 explains why equality
in the count also rules out extra real components of these axial systems.

For higher orders the same program compares ranks modulo 65537 in degree one more than
the number of variables. A nonzero minor there proves full span over the rationals.

## Independent check on twofold paths

`crossings.py` uses spin moments instead of the axial count to test for extra dihedral
points on the two order-two paths. In the half-turn chart the second moment Q has the
z axis as an eigenline. Any higher axial order perpendicular to z forces its eigenvalue
to occur in the other block as well. The test is

`V = a² − b² − c²` with `a = 3Qzz/2 − (n+2)/n` and `b+ic = (Qxx−Qyy)/2 + iQxy`.

It evaluates these three quadratics as polynomials on the predictor, allowing for the
error and its derivative. Here is the derivative bound in Section 5 notation. Put
`e = y − Y`. Differentiate `F + J e + A(Le,Le) = 0` in s and apply P. The terms in
`e'` have inverse norm at most two by the contraction test. The other three terms
are bounded by `12ε`, `8δ·2ε` and `2δ(2ε)²/ρ`, using degrees 12, 8 and 2 of F, J and L.
Thus `||e'|| < 44ε`, and `||x−X|| ≤ 4ε` and `||x'−X'|| ≤ 100ε` since `||L|| ≤ 2`
and `||L'|| ≤ 1`. The bounds hold with weak inequalities also for zero residual.

On the two positive half circles there are four simple crossings. At the tetrahedral
endpoint a, b and c vanish, and the bound `|c'| > |a'|` throughout the last interval
excludes another root. At two simple crossings the same eigenvalue test fails for a
second symmetric tensor R. To form R take the real part of the trace of the projector
times four spin operators, then contract two copies over their last three indices.
It transforms like Q by orthogonality. The two remaining simple crossings contain the
explicitly verified order-three junctions.
