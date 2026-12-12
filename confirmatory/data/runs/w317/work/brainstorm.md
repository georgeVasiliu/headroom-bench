# Brainstorm: minimise E = sum_{k=1}^{177} C_k^2 for binary length-178 sequence (LABS problem)

Score = floor(15842000000 / E), i.e. 10^6 * merit factor F = n^2/(2E). Baseline (all +) has E=1864105 -> score 8498.
Realistic target: best known merit factors for n~178 are ~8-9, i.e. E ~ 1800-2200 -> score ~7-8.8 million.

Approaches considered:

1. **Simulated annealing with single-bit flips (O(n) incremental delta)**. Simple, fast (~10^8-10^9 moves),
   classic LABS baseline. Tends to plateau around MF 6-7 for n~180. Good as a fallback / seed generator.

2. **Tabu search (best-improvement over all n single flips, tabu tenure on flipped bits)**. O(n^2) per iteration
   but n=178 so ~30k ops/iter -> ~10^4-10^5 iters/s. This is the classic strong LABS heuristic.

3. **Iterated local search (steepest descent to local optimum + random k-bit kick)**, restarts. Cheap, robust.

4. **Memetic / hybrid genetic algorithm**: population of locally-optimised sequences, uniform or
   "1-point at centre" crossover, mutation, tabu-search improvement, replace-worst. Literature (Gallardo,
   Cotta, Fernandez) shows this finds best-known merit factors up to n~300. Most promising for high score.

5. **Two-flip / generalised local search** (evaluate all pairs, or flips + block reversals) to escape
   single-flip local optima; O(n^2) delta per move for pair moves but can be restricted to promising pairs.

6. **Randomised restart with tabu tenure sampling** (tenure in [n/10, n/2]), keeping global best; simple
   and often nearly as good as the memetic approach.

7. **Real-valued relaxation**: treat a_i in [-1,1], minimise E (quartic) by gradient descent / Langevin,
   then round and repair with local search. Known to give good starting points.

8. **Structure exploitation**: search only over sequences with C_k = 0 for k odd (a "parity"/antisymmetric
   class), halving the effective number of terms; check empirically whether such sequences are competitive.

9. **Exact-ish branch and bound / SAT on partial assignments** — infeasible at n=178 (2^178 space), but
   could prove optimality of a plateau of moves around a candidate. Not worth budget.

10. **Population + crossover of correlation vectors / "GOA" (genetic offspring annealing)**: keep a pool of
    the best sequences found by (2), do crossover with a "common core" preserved, anneal the offspring.
    Cheap improvement over plain restarts, uses diversity.

Chosen plan: implement (1) as warm-up, then (2)+(3) (tabu search with restarts/perturbation), then wrap in
a memetic algorithm (4) with crossover + tabu improvement. All in C with incremental O(n) updates of the
correlation vector, saving the best sequence to disk whenever improved.
