# Brainstorm: minimise energy E = sum_{k=1}^{177} C_k^2 for binary length-178 sequence

Score = 15842000000 / E, so only relative improvements in E matter. Best known merit
factors F = n^2/(2E) for n~180 in the literature are ~8.5-9.5, i.e. E ~ 1700-1900.
Random sequences give E ~ n^2/2 = 15842 (score ~1e6). So the whole game is local search.

Approaches considered:
1. Random restarts + steepest descent (flip the bit with the largest energy decrease).
   Cheap O(n^2) per step, but gets stuck at F~6-7. Baseline only.
2. Tabu search over single-bit flips with randomised tenure, aspiration, and restarts
   after a stall. Literature (Halim/Yap/Halim) shows F~8-9 for n~100-200. Very simple,
   incremental delta evaluation O(n) per candidate flip, O(n^2) per step.
3. Iterated local search: local optimum, perturb by flipping k random bits, re-optimise,
   accept if better (or with a threshold). Good but weaker than tabu.
4. Self-avoiding walk / "lssOrel" (Brglez): keep LIFO stack of recently flipped bits so
   the walk never undoes itself; a very strong, simple LABS heuristic.
5. Memetic algorithm (MA-TS of Boskovic/Brglez/Brest): population of tabu-optimised
   local optima, uniform crossover, tabu improvement of children. State of the art for
   LABS, typically 2-5% better energy than plain tabu.
6. Skew-symmetric restriction (a_{n+1-i} = (-1)^? a_i) halves the search space and
   zeroes odd-shift correlations, but caps merit factor around 8; risky for n=178.
7. Simulated annealing with temperature schedule on delta-E. Works, but needs tuning and
   is usually worse than tabu for LABS.
8. FFT-based full energy recomputation after multi-bit perturbations (O(n log n) instead
   of O(n^2)) to allow huge perturbation sizes - not the bottleneck, delta updates are fine.
9. Genetic algorithm on the sign string with plain local search - dominated by 5.
10. Hybrid: tabu search with long-term memory (frequency-based penalty on rarely/never
    flipped bits) to diversify restarts.

Plan: implement (2) tabu search in C with fast O(n) delta evaluation and O(n^2) full
delta refresh per step, tune tenure/stall on short runs, then spend the rest of the CPU
budget on the best configuration, adding (5) a small memetic layer if time permits.
Save the best sequence found so far to disk after every improvement.
