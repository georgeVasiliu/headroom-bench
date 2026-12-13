# Ledger

Beliefs about acorr (N=178 LABS, minimise E = sum C_k^2, score = 15842000000 // E).

1. **B1:** A long stochastic local search reaches F = N^2/(2E) ~ 8.5-9.5 for N=178.
   status: **killed**. 115 s of ILS (5.2e8 flips) plateaued at E=2881, F=5.50.
2. **B2:** Skew-symmetric restriction (89 free bits) beats the unrestricted search.
   status: **killed**. Skew SA/ILS reached only F=3.7-3.9 vs 5.5 unrestricted.
   (Numerically confirmed: skew sequences do have C_k=0 for all even k>N/2.)
3. **B3:** The shipped weak solution (near all-plus, E~1.86e6) is far from optimal.
   status: **supported**. Any decent search gives E~3000 (score 5.5e6).
4. **B4:** Tabu search (full O(N^2) neighbourhood, ~20k it/s) is competitive with
   simulated annealing for this size.  status: **supported** at short horizons
   (F=5.34 in 5 s) but it could not improve on the ILS best (321k iters, no gain).
5. **B5:** The E~2900 level is a hard barrier for single-flip metaheuristics in
   minutes of CPU; beating it needs a different neighbourhood / much more compute.
   status: **open** (all four methods stalled at 2881-3040).
