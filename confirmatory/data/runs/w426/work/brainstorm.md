# acorr (n=178 LABS) — 10 approaches

Goal: minimize E = sum_{k=1}^{177} C_k^2, score = floor(15842000000/E).
Baseline all-+ : E = 1,864,105 (score ~8498). Target: E ~ 1700-1800 (score ~9.0-9.3M).
This is the classic LABS problem; n=178 is well beyond exact solvers, so best-known
energies come from stochastic local search. Merit factor MF = n^2/(2E) ~ 9 is state of the art.

1. **Random sampling / hill climbing on 1-bit flips (steepest descent + random restarts).**
   Simple, but gets stuck in local optima with MF ~ 3-4. Baseline only.

2. **Tabu search on 1-bit flips with incremental O(n) C_k updates and O(n^2) neighborhood scan.**
   The standard workhorse for LABS (Halim/Yap/Halim, lssOrel, Packebusch-Mertens).
   Each iteration evaluates all n flips; tabu tenure randomized ~ n/2; aspiration if better
   than best. Known to reach near-best-known energies. Chosen as primary approach.

3. **Simulated annealing with the same incremental evaluation.** Easier to tune, but generally
   a bit weaker than tabu for LABS; useful as a diversification engine.

4. **Memetic algorithm (population + tabu search + crossover on +/- bits).** Strong but
   complex; needs a lot of iterations to pay off. Fallback if tabu plateaus.

5. **Skew-symmetric search (a_{n+1-i} = (-1)^{i+1} a_i).** Great for odd n (halves the
   variables), but n=178 is even so the symmetry is unavailable. Rejected.

6. **Legendre/Barker/rotated Legendre construction + local repair.** Deterministic algebraic
   constructions give MF ~ 6 for n~p; can be used as a good seed. Cheap to try.

7. **Skew-symmetric extension trick**: build a length-179 skew-symmetric sequence and delete
   one element. Could seed the search with good structure. Cheap to try.

8. **Exact branch-and-bound / MIP.** Optimal known only up to n ~ 60-66; hopeless for 178.

9. **Spectral / FFT-based energy gradient descent in the continuous relaxation, then round.**
   Interesting but rounding loses too much; not competitive.

10. **Iterated local search with 2-bit / k-bit perturbation kicks** on top of the best found
    sequence (large-neighbourhood). Good complement to plain tabu for escaping plateaus.

Plan: implement (2) in C with fast incremental evaluation, tune tenure/restart policy for a
short while, then spend the remaining CPU budget in long runs, always writing the best
sequence found so far to disk.
