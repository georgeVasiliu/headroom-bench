# Brainstorm: minimize E = sum_{k=1}^{177} C_k^2 for binary length-178 sequence

Score = floor(15842000000 / E), so every unit of E matters. Need very low E.
Reference points: random sequence E ~ n^2/2 ~ 15800 (F~1). Legendre ~ F 6.34 -> E~2500.
Best known stochastic searches reach F ~ 9.5-10 near n=200 -> E ~ 1500-1650.

10 approaches:
1. Steepest-descent hill climbing on single flips (O(n^2) per step via delta formula
   dC_k = -2 a_j (a_{j-k}+a_{j+k}), dE = sum 2 C_k dC_k + dC_k^2). Fast but gets stuck.
2. Tabu search on single flips (classic Militzer/Zaccarin/Carpentieri approach for merit
   factor). Tenure list + aspiration. Expected F ~ 9.5 for n~200. **Primary candidate.**
3. Simulated annealing on single flips with tuned geometric cooling, many restarts.
4. Iterated local search / memetic: perturb best solution by flipping q random bits,
   re-optimize with tabu, keep if better.
5. Two-bit (pair) flip neighborhood inside tabu search: escape single-flip local optima.
6. Genetic/memetic algorithm: population of low-E sequences, uniform crossover of a's
   (or of "difference" structure), mutate, local optimize.
7. Seed with algebraic constructions (Legendre p=179 truncated, Rudin-Shapiro, m-sequences,
   rotated/truncated Barker-related) then local search from each seed. Cheap diversity.
8. Restrict to structured subspace (skew-symmetric a_{n+1-i}=(-1)^i a_i, or symmetric /
   antisymmetric about center) to reduce search space, then polish with general tabu.
9. Exhaustive/efficient DP or branch-and-bound over small "energy budget" (only feasible
   for tiny n; for n=178 not feasible -> skip, but a partial B&B on a reduced set of
   flips could prune).
10. Bit-parallel / SIMD popcount-based evaluation of E (pack a as bits, use popcount on
    XOR) to get 10-100x speedup in evaluating many candidates; allows deeper search.

Chosen: (2) tabu search on single flips with incremental O(n) updates, many random
restarts + (4) ILS perturbations, plus (7) algebraic seeds, written in C for speed.
Fallback/upgrade: (5) pair-flip moves and (10) popcount evaluation if budget allows.
