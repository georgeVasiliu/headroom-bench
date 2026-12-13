# acorr / LABS n=178 — 10 approaches

Problem: minimise E = sum_{k=1}^{177} C_k^2 over binary +-1 sequences of length 178.
Score = floor(1.5842e10 / E). Random sequence: E ~ 1.6e4 (score ~1e6).
Best known merit factor MF = n^2/(2E) for n~180 is ~9, i.e. E ~ 1760, score ~9e6.

Approaches brainstormed:
1. Random restarts + steepest descent (1-flip local search). Simple, each local optimum
   costs O(n) flips * O(n^2) neighbourhood. Baseline.
2. Tabu search over 1-flip neighbourhood (Halim/Yap/Halim style) with aspiration. Known
   to be one of the strongest simple LABS heuristics; escapes local optima, no restart needed.
3. Simulated annealing with O(n) incremental delta per single random flip (cheap per step,
   ~1e6 steps/s) — weaker per step than tabu but many more steps.
4. Iterated local search: local optima + random k-bit kicks (k=2..8), accept if better.
5. Memetic / genetic algorithm with tabu search as the local improver (xLastovka).
6. Skew-symmetric restriction: for odd n, a_{n+1-i}=(-1)^{i+1}a_i forces all even-shift C_k=0,
   halving the search space and giving record merit factors. n=178 is even, but one can search
   skew-symmetric length 179 and delete one element -> seed candidates for n=178.
7. Quadratic-form / eigenvalue heuristics: minimise sum_k C_k^2 via continuous relaxation
   (sign of leading eigenvector of the "aperiodic autocorrelation" quadratic form), then
   local search. Good seeding, usually worse than tabu at the end.
8. Exhaustive/DP over "structured" families (e.g. Legendre/Jacobi sequences, m-sequences,
   Rudin-Shapiro, Barker-based). Fast to try, occasionally competitive at small n only.
9. Beam search / large-neighbourhood search: fix a window of bits, exhaustively optimise
   the window (2^w for w<=20) while the rest is fixed — a big-neighbourhood descent.
10. Self-avoiding walk (SAW) in the space of 1-flip moves (Bošković/Brglez/Brest) — record
    holder for LABS up to n~200; more elaborate tabu variant with walk memory.

Chosen: (2) tabu search with full 1-flip neighbourhood evaluated in O(n^2) with an exact
closed-form delta (delta_j = -4 a_j sum_k C_k (a_{j+k}+a_{j-k}) + 4 sum_k (a_{j+k}+a_{j-k})^2),
plus restarts from random and periodic restarts from the incumbent best with kicks (mix of 4).
If time allows, seed with skew-symmetric-derived candidates (6).
