# Approaches for LABS n=178 (minimise sum of squared aperiodic autocorrelations)

Baseline: all-ones gives E = sum_{j=1..177} j^2 = 1864105 -> score 8498. We need E ~ 1800-2500.

1. **Steepest descent + random restarts (full 178 bits).** O(n^2/2) delta per step. Fast but
   gets stuck around E~3500-4500. Good as a baseline / component.
2. **Tabu search on single-bit flips (full 178).** Tabu tenure on flipped variable, aspiration
   when a new global best is reached. Delta for all j costs sum_k (n-2k) ~ 7832 ops. Very fast
   (~1M+ flips/s). Standard, strong for LABS.
3. **Self-avoiding walk / lssOrel style.** Tabu + hash of recently visited solutions (64-bit
   incremental hash) to forbid revisiting; restarts from best after stagnation. State of the art
   family for LABS up to n~200.
4. **Extremal optimisation (tau=1.4).** Rank-based selection of worst local fitness; good but
   needs O(n^2) per flip too; comparable to tabu.
5. **Simulated annealing with adaptive/reheat schedule.** Simple, usually a bit weaker than tabu
   for this size but cheap to try.
6. **Skew-symmetric restriction (n even).** a_{n+1-i} = (-1)^i a_i => all odd C_k = 0, energy =
   sum over even k, only 89 free bits. Known best-known solutions for even n are frequently
   skew-symmetric and reach merit factor ~9+. Pair flips keep skew-symmetry; delta cost ~2-4x
   a full flip but search space is 2^89.
7. **Memetic / genetic algorithm** (population of good sequences, uniform crossover + local
   search). Powerful but heavy bookkeeping; needs a good local search anyway.
8. **Branch and bound / exhaustive for the half sequence.** Infeasible at 89 bits.
9. **Rotated / "periodic" constructions (Legendre, m-sequences, Rudin-Shapiro, Galois).** Give
   merit factor ~6.3 asymptotically (E~2500 for n=178) as guaranteed fallback; can be seeds.
10. **Iterated local search: tabu/descent then perturbation kicks (flip k random bits).** Cheap
    diversification on top of (2)/(3).

## Plan
Implement (2)+(3) with tunable tenure + restarts, in C, both for the full 178-bit problem and for
the skew-symmetric 89-bit problem (6). Tune briefly, then run the best configuration for the
remaining CPU budget, saving the best sequence found to disk continuously.
