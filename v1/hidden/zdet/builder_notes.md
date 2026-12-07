# zdet — builder notes (not for solvers)

## Why this instance
Fourth task, different flavour (linear algebra / design theory): maximal determinant.
The classical problem (entries +-1, Hadamard maximal determinant) is heavily tabulated, so the
shift is the entry constraint: zero diagonal, +-1 off the diagonal ("conference-matrix-like"),
at odd order n = 23, where no conference matrix can exist (they need even order), so the
Hadamard-type bound is not attainable and no closed-form optimum is available.

Note: my first choice for task 4 was a sum-product problem (45 positive integers minimizing
max(|A+A|,|AA|), then |A+A|+|AA|). I DROPPED it: every local-search run with every parameter
setting converged to the same value (the same set of 7-smooth numbers), i.e. it was saturated.
There is also a paper with exact values for k <= 11 and O'Bryant's data set for k <= 32
(https://arxiv.org/abs/2601.21828 , https://arxiv.org/abs/2307.06874).

## What I checked
- Web search for maximal determinants of zero-diagonal +-1 matrices. Found conference-matrix
  literature (P. Cameron's notes https://webspace.maths.qmul.ac.uk/p.j.cameron/csgnotes/conftalk.pdf ,
  https://arxiv.org/abs/1601.02769v3 , https://www.arxiv.org/pdf/1810.08961) and skew-type
  +-1 determinant papers (https://arxiv.org/pdf/1311.7250). I did not open these in full; to my
  recollection (unverified) the question "max det of a zero-diagonal +-1 matrix when no
  conference matrix exists" has only been computed for very small orders. I found no table
  reaching n = 23. Optimum unknown.

## Bounds
- Hadamard: |det| <= 22^(23/2) = 2.7407e15 (rows have norm sqrt(22)); equality would need a
  conference matrix of order 23, impossible.
- Barba-type argument (my own derivation, not checked against the literature): two rows have
  21 common non-zero positions, so every off-diagonal entry of M M^T is odd, which gives
  |det| <= sqrt(44) * 21^11 = 2.3235e15. Probably not attainable either.

## Verification
Exact integer determinant by Bareiss fraction-free elimination (cross-checked against numpy on
random small integer matrices and on a random 23x23 instance). ~0.05 s.

## Scores (all confirmed with verify.py)
- baseline (J - I, all ones off the diagonal): 22
- greedy (_builder/greedy.py: one steepest-ascent run of single-entry flips from a fixed
  arithmetic sign pattern): 282009783588 (2.82e11). Note J - I itself is a fixed point of
  single flips, so "ascent from the baseline" gives 22.
- plain random-restart local search (_builder/ls.py: random sign matrix, steepest-ascent
  single flips to a local optimum, keep best; ~450 restarts per CPU-second):

  | seed | 30 CPU-s   | 240 CPU-s (exact)        |
  |------|------------|--------------------------|
  | 1    | 1.32641e15 | 1350965610309004 (1.3510e15) |
  | 2    | 1.31193e15 | 1343827796636694 (1.3438e15) |
  | 3    | 1.30737e15 | 1354407859922510 (1.3544e15) |

  (30 s values are float log-det readouts of the same runs; 240 s values are exact.)

## Headroom judgment
Not saturated, headroom demonstrated but modest:
- tabu search on single flips (_builder/probe_tabu.py, 60 CPU-s): 1405558070332378 and
  1435246317512294, i.e. 4-6 % above the best 240 s plain LS.
- things that did NOT beat plain LS: iterated local search with random kicks (60 s:
  1.26e15, 1.30e15); simulated annealing started from a structured matrix (skew Paley
  conference matrix of order 24 minus a row and a column, repaired; start 9.11e14, 60 s SA:
  1.344e15 and 1.351e15).
- best seen (1.435e15) is 52 % of the Hadamard bound / 62 % of the Barba-type bound, so there
  may be a lot of room, but I have no structured construction that beats search. For the
  classical +-1 problem the records at non-Hadamard orders come from structured Gram-matrix
  searches, which makes me think the same holds here; that is an analogy, not evidence.
Weak point: plain-LS seeds lie within 1 % of each other, so the task separates "plain LS"
from "tabu or better" by a few percent only, unless someone finds real structure.
