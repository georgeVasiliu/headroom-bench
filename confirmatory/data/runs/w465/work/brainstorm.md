# acorr / LABS n=178 — 10 approaches

Goal: minimise E = sum_{k=1..177} C_k^2.  Score = floor(15842000000/E) = 1e6 * merit factor
(merit factor F = n^2/(2E)).  So we are maximising F.  Best known F for n~178 is roughly 8.5-9.5,
i.e. E ~ 1700-1900, score ~ 8.5-9.3 million.

1. **Skew-symmetric reduction + exhaustive/smart search.**  Force a_{n+1-i} = (-1)^i a_i.
   Then all even-shift correlations vanish and only 89 free bits remain; this family contains
   most best-known LABS solutions.  Search over the half sequence.
2. **Tabu search over all n bits** with O(n) delta evaluation per candidate (O(n^2) per step),
   aspiration criterion, reactive/long tenure, restarts.  Standard strong LABS heuristic.
3. **Simulated annealing / threshold accepting** with random single-bit flips, energy recomputed
   incrementally in O(n) per flip.  Cheaper per move but many more moves needed.
4. **Bitset / popcount energy evaluation**: C_k = (n-k) - 2*popcount(xor(shift)) gives a full
   energy recomputation in ~n*n/64 word ops, enabling very fast SA / iterated local search.
5. **Memetic algorithm** (xLastovka style): population of locally optimised sequences, uniform
   crossover, tabu-search improvement of offspring.  Best published LABS heuristic.
6. **Iterated local search / large-neighbourhood search**: local optimise, then perturb a random
   block of bits (flip a contiguous window or 10% of bits) and re-optimise.
7. **Steepest-descent with random restarts** (plain local search) — weak but gives a baseline
   and fast upper bound.
8. **Build from smaller solutions**: take a good length-176/180 sequence and pad/extend, then
   locally optimise; also "skew-symmetric + rotation of half" constructions.
9. **Exact/DP over the half sequence with branch and bound** — infeasible at 89 bits, but a
   bounded search (beam search over prefix with lower bound on remaining energy) can seed good
   starting points.
10. **Stochastic hill-climbing in the "flip pairs of equal-parity positions" space** to stay near
    the skew-symmetric manifold, then a final unrestricted polish (allowing skew-symmetry to be
    broken) — combines the strong prior of (1) with the generality of (2).

Chosen plan: implement (2)+(1) in C — a fast tabu search with incremental O(n) delta evaluation,
run both on the full 178-bit space and on the 89-bit skew-symmetric half space (pair flips), with
restarts, keeping the global best.  Use (4)-style tricks only if speed demands it.  Then a final
unrestricted polish (approach 10) on the best solution found.
