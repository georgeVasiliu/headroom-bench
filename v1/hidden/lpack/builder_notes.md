# lpack — builder notes (not for solvers)

## Why this instance
Family: "pack n circles, maximize sum of radii" (AlphaEvolve did the unit square with n=26, 32
and a perimeter-4 rectangle with n=21; Packomania tabulates equal-circle packings).
Shift: container is an asymmetric, non-convex L-shape ([0,2]x[0,1] ∪ [0,1]x[0,1.6], area 2.6)
with a re-entrant corner, and n = 28. The re-entrant corner lets a disk "wrap" the corner,
which no rectangle instance has; the two arms have different widths (1 and 0.6 tall strip /
1 wide), so no symmetry of the square instances carries over.

## What I checked
- Web search for sum-of-radii packings in L-shaped regions: only unit-square / rectangle
  instances showed up (AlphaEvolve-style benchmarks: OpenEvolve, ShinkaEvolve, CodeEvolve,
  ThetaEvolve), e.g. https://arxiv.org/pdf/2509.19349 , https://arxiv.org/pdf/2510.14150 ,
  https://arxiv.org/pdf/2511.23473 , https://github.com/algorithmicsuperintelligence/openevolve .
- https://arxiv.org/pdf/2605.04850 ("Out-of-the-Box Global Optimization for Packing Problems")
  came up in the search; I did NOT read it in full, so I cannot rule out that it has some
  L-shaped container, but this exact region (2 x 1 plus 1 x 1.6, n = 28) is very unlikely.
- No table of values for this instance found. Optimum unknown.

## Bounds / near instances
- Trivial upper bound (Cauchy-Schwarz + area): sum r <= sqrt(n*A/pi) = sqrt(28*2.6/pi) = 4.8138.
  Not attainable.
- Near instance for scale: unit square n=26 best known about 2.635 (AlphaEvolve and follow-ups). Scaling by
  sqrt(n*A) predicts about 4.41 here, consistent with what the searches below find.

## Verification
Exact rational arithmetic (fractions), zero tolerance, touching allowed. Decimal tokens are
capped at 3+25 digits so exact arithmetic stays fast (verify ~0.1 s).

## Scores (all confirmed with verify.py)
- baseline (28 equal circles r=0.125 on a square grid in the bottom arm): 3.500000
- greedy (_builder/greedy.py: repeatedly place the largest circle that fits, centres on a
  0.02 grid, radius capped at 0.25): 3.722602
- plain random-restart local search (_builder/ls.py: random centres, SLSQP, keep best;
  about 4.5 restarts per CPU-second):

  | seed | 30 CPU-s | 240 CPU-s |
  |------|----------|-----------|
  | 1    | 4.383883 | 4.387380  |
  | 2    | 4.380064 | 4.380064  |
  | 3    | 4.372468 | 4.382525  |

## Headroom judgment
Not saturated: the three seeds differ in the 3rd decimal and none is a repeat. A slightly
smarter search already beats the 240 s local search: basin hopping from the LS outputs
(_builder/probe_bh.py, 60 CPU-s) reached 4.393174 and 4.391156. So at least +0.006 above
plain LS is available, and I expect the true optimum to be somewhat higher still (maybe
4.40-4.42; guess, not a bound). Caveat: as with all sum-of-radii problems the differences
between good methods are small in relative terms (0.1-0.5 %), so score differences between
solvers will be in the 3rd decimal. Structural idea space: choice of size classes, how the
re-entrant corner is used, how the 0.6-high arm is filled (two rows vs. one row of big disks).
