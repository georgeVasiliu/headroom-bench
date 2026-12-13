# acorr (N=178, minimise E = sum C_k^2). Score = 10^6 * merit factor F, F = N^2/(2E).

Note: score = floor(1e6 * 178^2/(2E)) = floor(1e6 * F). So score is merit factor in micro-units.
Random sequence: E ~ N^2/2 = 15842 -> F ~ 1. Best known F for N~180 is roughly 9-10,
i.e. E ~ 1600-1800, score ~ 9-10 million.

## 10 approaches

1. **Simulated annealing on single-bit flips with incremental C_k updates.**
   Flipping a_j changes C_k by -2 a_j (a_{j+k}+a_{j-k}); O(N) per move, O(1) to update E.
   Thermal cycling (geometric T from ~6 to ~0.05) with restarts. Cheap, millions of moves.

2. **Multi-start steepest descent (greedy single-flip hill climbing).**
   O(N^2) per sweep, fast to a local min; then restart from random. Baseline.

3. **Iterated local search / basin hopping (perturb q random bits, descend, accept if better).**
   Escapes single-flip local minima cheaply; usually beats plain SA here.

4. **Tabu search over single flips** (best non-tabu move, reverse move tabu for tenure ~5-10,
   long-term memory / restart on stagnation). Literature says this is strong for merit factor.

5. **Memetic algorithm**: population of locally-optimal sequences, crossover = block exchange
   / uniform crossover, mutation + descent on offspring.

6. **Legendre / m-sequence seeds**: rotated Legendre sequences (p=179) truncated to 178, or
   quadratic-residue sequences with all rotations, then local search. Guarantees F~6.3 start.

7. **Skew-symmetric construction** (a_{N+1-i} = (-1)^i a_i, only for odd N) - use for N=177/179
   then truncate/extend; halves the free parameters and these sequences are known good.

8. **Spectral / continuous relaxation**: E = (1/2pi)∫|A|^4 - stuff; minimise max|A|^2 by phase
   design (chirp-like), then round to +-1 and locally improve. Unlikely to beat search.

9. **Branch and bound / exhaustive for small sub-blocks** (fix most bits, enumerate 20-25 bits
   exactly). Too weak alone for N=178 but could polish.

10. **Pair-flip (2-opt) neighbourhood at local minima**: enumerate all N(N-1)/2 double flips
    (O(N^3) per sweep but N=178 -> 5.6M, fine) to escape 1-flip local minima exactly.

## Chosen plan
Hybrid: incremental-update engine + iterated local search (perturb q bits, steepest descent,
SA-ish acceptance / record-to-record) + occasional 2-flip descent, plus tabu-style runs and
Legendre seeds. Written in C for speed, best-so-far written to disk continuously.
