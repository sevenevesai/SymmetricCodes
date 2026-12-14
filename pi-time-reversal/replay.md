# Replaying the time-reversal code certificates

The [README](README.md#reproduce) gives the commands. All run from the repository root.

## Environment

Python 3.13 with python-flint 0.7.1 (certify), NumPy 2.1.3 and SciPy 1.15.1 (search,
preconditioner) and mpmath 1.3.0 (crosscheck). The scripts set BLAS threads to one.

## Records

[centres.txt](centres.txt) holds proposals, not solutions: one line per code with `d n k`,
the `k` frozen coordinate indices, then `2n+2` integers `Y` in units of `2^-64`.

- Odd `n` (Kramers): `f_w = 2^-(64+s_w) (Y_w + i Y_{n+1+w})`, `s_w = bitlength(C(n,w)) // 2`,
  and the code is `span{f, Θf}`.
- Even `n` (real): `Y = (a, b)` and `2^(64+s_w) f_w` is `a_2w + i a_2w+1` for `w < n/2`,
  `(-1)^w` times its conjugate at `n-w`, and `a_n` (times `i` when `n/2` is odd) at `n/2`;
  `g` likewise from `b` (`reversal.real_basis`).

The frozen coordinates keep their exact values. They remove scale, the change of frame
(`Sp(1)` on a Kramers plane, `SO(2)` on a real frame) and the directions of the local family
of codes; `search.py` picks them by pivoted QR on the kernel of the derivative.

## What a PASS proves

1. The integer tensors `T_lq` (string coordinates, `T_ll = (J+)^l`, `T_l,q-1 = [J-, T_lq]`)
   close at rank `l` and satisfy the adjoint relation, checked exactly. Their span over
   `l <= t` is the set of compressions of operators of weight at most `t` to the symmetric
   subspace, so distance `>= d` means every rank below `d` compresses to a scalar.
2. Time reversal reverses every `J` component, so rank-`l` Hermitian operators have parity
   `(-1)^l`. On a Kramers plane this makes even ranks scalar (Kubischta and Teixeira). For
   real codes `real_forms` verifies the resulting pattern exactly for each basis operator and
   keeps only the conditions that are not automatic.
3. The free coordinates of the recorded centre are refined by Newton steps at 512 bits. The
   Krawczyk test then shows `K(Y) - c` inside the open box of radius `2^-160` about the
   refined centre, so the square system has a unique zero there and its Jacobian is
   nonsingular on the box. The full derivative is then onto, which is the regularity
   statement of the paper. The refined centre is not written to a file.
4. A rank-`d` equation is bounded away from zero on the box, so the distance is exactly `d`.
   A coordinate of `f` is nonzero on the box; for real codes the rank-0 equations then make
   `g` orthogonal to `f` with the same norm.

Controls: with Newton skipped (`certify.PREC = 40` before calling `certify.certify`) the
recorded float centre at `(11, 85)` gives `|K-c| <= 2.2e-16` and the record fails. Replacing
`reversal.real_basis` by plain conjugation without the `(-1)^w` sign raises the parity error at
rank one.

## Searches

Numerical evidence only; no statement of the paper depends on it.
`python pi-time-reversal/search.py d n --trials T --seed S`, with
`--append pi-time-reversal/centres.txt` for the records (seed 1; seed 0 for distances 5
and 9). Found counts the starts that reach a residual below `1e-13`; the best of them is also
checked for full derivative rank. `E(n)` is the
dimension of the local family predicted by the count of equations; a regular code needs
`E(n) >= 3`. Times are from a desktop that was running other searches.

| type | d | n | E(n) | seed | found / starts | best residual | time |
|---|---|---|---|---|---|---|---|
| Kramers | 7 | 35 | 5 | 2 | 0/400 | 5.3e-3 | 309 s |
| Kramers | 9 | 57 | 4 | 2 | 0/400 | 1.2e-2 | 969 s |
| Kramers | 9 | 59 | 8 | 0 | 5/5 | 5.9e-17 | 0 s |
| Kramers | 11 | 83 | -1 | 2 | 0/100 | 8.0e-3 | 642 s |
| Kramers | 11 | 85 | 3 | 1 | 1/6 | 1.3e-16 | 32 s |
| Kramers | 13 | 119 | 2 | 2 | 0/100 | 2.5e-5 | 1679 s |
| Kramers | 13 | 121 | 6 | 1 | 6/6 | 5.6e-17 | 4 s |
| Kramers | 15 | 159 | 1 | 2 | 0/30 | 1.1e-4 | 1048 s |
| Kramers | 15 | 161 | 5 | 1 | 5/6 | 6.8e-17 | 47 s |
| Kramers | 17 | 205 | 0 | 2 | 0/40 | 6.3e-5 | 3003 s |
| Kramers | 17 | 207 | 4 | 1 | 4/6 | 7.0e-17 | 183 s |
| Kramers | 19 | 259 | 3 | 1 | 1/6 | 1.2e-16 | 778 s |
| Kramers | 21 | 319 | 6 | 1 | 4/4 | 9.0e-17 | 81 s |
| Kramers | 23 | 383 | 5 | 1 | 2/3 | 8.1e-17 | 614 s |
| real | 6 | 28 | 5 | 2 | 0/100 | 1.6e-2 | 48 s |
| real | 8 | 48 | 4 | 2 | 0/100 | 2.0e-2 | 172 s |
| real | 10 | 74 | 3 | 2 | 0/100 | 6.5e-3 | 506 s |
| real | 12 | 106 | 2 | 2 | 0/40 | 3.5e-4 | 545 s |
| real | 12 | 108 | 6 | 1 | 6/6 | 8.9e-17 | 2 s |
| real | 14 | 144 | 1 | 2 | 0/16 | 2.9e-4 | 473 s |
| real | 14 | 146 | 5 | 1 | 4/4 | 9.3e-17 | 9 s |
| real | 16 | 190 | 4 | 1 | 3/4 | 1.1e-16 | 89 s |
| real | 18 | 240 | 3 | 1 | 3/4 | 1.2e-16 | 164 s |

The rows for `(7, 35)`, `(9, 57)`, `(13, 119)` and `(17, 205)` were run with an earlier
version of `search.py` that had the Kramers equations only.
