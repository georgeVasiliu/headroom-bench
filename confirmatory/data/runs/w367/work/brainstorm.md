# Brainstorm: minimise sum of squared aperiodic autocorrelations, n=178 (LABS problem)

Current baseline: all-`+` gives E = sum_{j=1..177} j^2 = 1,863,?; score 8498. Target: E ~ 1800 (score ~8.8M).

1. **Simulated annealing on single bit flips** with O(n) incremental delta-E evaluation.
   Classic, strong for LABS. Tune T0/T1, geometric cooling, restarts.
2. **Tabu search** (Halim/Yap/Halim style): each iteration evaluate all n flips, take best
   non-tabu (aspiration on global best), reactive tenure ~ n/4. Best published LABS heuristic class.
3. **Iterated local search / descent + kick**: steepest-descent to local optimum (O(n^2) per step),
   then perturb k random bits, re-descend, accept if not worse; keeps basin-hopping.
4. **Memetic / genetic algorithm** with local-search mutation, population + crossover of good sequences.
5. **Self-avoiding walk / strategic oscillation** in energy landscape with tabu of recently flipped bits.
6. **Threshold accepting / great deluge** (accept if E <= threshold, threshold decays) - simpler than SA.
7. **Exhaustive/DP or algebraic construction** (Legendre sequences, m-sequences, Rudin-Shapiro, Golay)
   as seeds; known merit factors ~ 3-6, so only useful as SA seeds.
8. **Spectral / Fourier formulation**: E = (1/2pi) integral |A(w)|^4 ... continuous relaxation with
   L-BFGS on sphere then rounding + local search. Weaker for n=178 but a good seed generator.
9. **Exact branch and bound** for n=178 - infeasible (2^178).
10. **Hybrid parallel multi-start**: many short SA runs from random + Golay seeds, keep global best,
    plus final steepest-descent polish and a long tabu run on the incumbent.

Chosen plan: (10) built on (1)+(2)+(3): C implementation, incremental O(n) deltas, SA with reheats
from many random starts, plus a tabu search refinement stage, best-so-far written to disk continuously.
