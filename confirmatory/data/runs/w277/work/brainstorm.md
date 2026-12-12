# apdisc: 10 approaches (N=650, minimise E = sum_{d,m} S(d,m)^2)

Lower bound: S(d,m) is odd when m is odd, so E >= #{pairs with m odd} = 2383.
Also every delta of a single-bit flip is a multiple of 4, so E = 3 (mod 4) always.

1. Periodic patterns (+-+-..., ++--, blocks).  FAILS structurally: if x has period p,
   then for any d multiple of p every x_{jd} is the same value, so S(d,m) = +-m and the
   energy explodes. Alternating gives 1.38e7.
2. Thue-Morse / Rudin-Shapiro (automatic sequences, small 2-adic structure).
   Baseline 1.15e6 / 8.3e5 -- better than alternating but far from good.
3. Liouville / completely multiplicative x. Then x_{jd} = x_j x_d, so every AP
   subsequence is +- the whole sequence. E = sum_d P(floor(N/d)). Gives 148043.
4. Rotation / Sturmian codings x_i = sign({i a} - 1/2), scanned over ~1000 rationals,
   offsets and irrationals (golden, sqrt2, sqrt3, pi, e). Best 15115 -- good but
   dominated by local search.
5. Continuous relaxation (min x^T Q x on the box [-1,1]^650). Useless: Q is PSD so the
   optimum is x = 0. (Eigen/spectral heuristics share this flaw.)
6. Greedy left-to-right construction.  Fast but much worse than local search.
7. Simulated annealing with single flips (fixed/geometric temperature).  Worse
   (2.1e4); the landscape needs coordinated multi-bit moves.
8. Late-acceptance hill climbing (history length 5k/20k), 26M flips: 1.2e4-1.4e4.
   Fast but shallow local optima.
9. Tabu search with steepest single flips (tenure 5..20), ~850k flips: 1.19e4.
10. **Iterated local search (chosen)**: exact O(tau(i)) delta evaluation via maintained
    suffix sums T(d,k) = sum_{m>=k} S(d,m); random-order first-improvement descent with
    plateau moves; kick of 1-3 random bits; keep-if-not-worse; occasional bigger kick.
    This dominated everything: 10899 -> 9755 -> 9115 -> 8363 -> 8311.
