# apdisc: minimize E = sum_{d,m: md<=650} (sum_{j<=m} x_{jd})^2 over x in {+-1}^650

Key structural facts
- E = sum over pairs (n,n') with n=jd, n'=j'd of x_n x_{n'} * (L_d - max(j,j') + 1),
  where d runs over common divisors of n,n'.  So E is a QUADRATIC FORM x^T C x with
  C(n,n') = sum_{d | gcd(n,n')} (floor(650/d) + 1 - max(n,n')/d).
- Equivalently, flipping x_i changes only subsequences with d | i; the cost of one flip is
  sum_{d|i} (L_d - i/d + 1) ~ O(N^2) total per full sweep of all 650 flips (~3.5e5 ops).
- For each d, S_d(m) = m mod 2, so per-d lower bound is ceil(L_d/2); summed LB ~ 2200.
- 325 of the total comes for free from d > 325 (L_d = 1).  Naive alternating sequence is
  catastrophic for even d (constant subsequence).

Ten approaches
1. Simulated annealing on the 650 bits with incremental suffix updates per divisor
   (maintain S_d[m] arrays, accept by Metropolis).  Cheap O(3.5e5) per sweep.
2. Threshold accepting / tabu search with restarts and best-solution tracking.
3. Basin hopping: steepest-descent 1-opt coordinate descent, then random k-bit kicks.
4. Spectral: smallest eigenvector of C (relaxation of x^T C x with ||x||^2 = N),
   round by random hyperplane, then polish with (1)/(3).
5. Algebraic constructions: x_n = lambda(n) (Liouville), Thue-Morse, Dirichlet characters
   mod q, x_n = (-1)^{v2(n)} * (odd part pattern); gives S_d(m) proportional to a
   Mertens-type sum -> small.  Then local-search refinement.
6. Recursive 2-adic construction: x_n = a_{v2(n)} * y_{oddpart(n)}; optimize over levels
   and refine blocks by DP.
7. Greedy left-to-right construction minimizing the *completed* part of the energy,
   with lookahead; use it as SA initialization.
8. Large-neighbourhood search: fix a block of the sequence, exactly optimize it (or
   SA it) while others are frozen; cycle over blocks of various sizes.
9. Multi-scale / block-coordinate descent on top of a "good" random initialization:
   optimize positions in random order but with strict improvement, plus tie-breaking.
10. Population/genetic: keep a pool of low-E sequences, recombine by crossover on
    halves, mutate with SA.

Chosen plan: (1)+(3)+(4)/(5) hybrid.  Because the energy is a cheap-to-evaluate quadratic
form, a well-tuned C simulated annealer with reheats, initialized from several seeds
(alternating, Liouville, spectral rounding, random), plus basin hopping should dominate
any pure algebraic construction.  Will measure LB ~2200 to know the headroom.
