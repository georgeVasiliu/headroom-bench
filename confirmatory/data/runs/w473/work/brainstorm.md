# LABS n=178 — approaches

Goal: minimize E = sum_{k=1}^{177} C_k^2, score = floor(15842000000/E) ~ 10^6 * merit factor F, F = n^2/(2E).

Random sequence: E ~ sum (n-k) = 15753, F~1. Best known LABS have F ~ 9-10 at this length => E ~ 1600-1800.

1. **Full-space tabu search.** Maintain C[] incrementally; each step evaluate all 178 single-bit flips
   (O(n) delta each), pick best non-tabu (aspiration), tabu tenure ~ n/2, restart on stagnation.
2. **Structural reduction (half-skew).** For even n, C_k is odd for odd k so it can never be 0, but the
   structure a_{n+1-i} = (-1)^i a_i (89 free bits) forces C_k = +-1 for *every* odd k — the theoretical
   minimum for the odd part (total 89 instead of ~7900). Then only even shifts matter: E = 89 + sum_even C_k^2.
   Search space halves to 2^89 and each C_even = 2*(autocorrelation of the first half at even shift).
3. **Simulated annealing / threshold accepting** with O(n) incremental delta flips; cheap per flip, many flips.
4. **Memetic / GA**: population of sequences, crossover (uniform on halves), tabu-search local improvement.
5. **Self-avoiding walk (lssOrel style)**: random non-recent flip that improves or least-worsens, keep best.
6. **FFT-based multi-flip moves**: evaluate 2-bit flip neighbourhoods cheaply via FFT to escape local minima.
7. **Algebraic constructions as seeds**: Legendre/rotated-Legendre (p=179), chirp, Rudin-Shapiro, m-sequences,
   then local search. (Legendre gives F~6.3, a strong start vs random F~1.)
8. **Exhaustive/B&B on a suffix**: fix most bits, enumerate a block of ~20 tail bits exactly.
9. **SDP / spectral relaxation** of sum C_k^2 — not practical at this size.
10. **Iterated local search**: steepest descent to local min, then random k-bit perturbation, accept if better
    (or with small probability), repeat with restarts.
11. **Quarter/deeper symmetry**: impose extra sign patterns to shrink dimension further (risk: loses optimum).
12. **Portfolio run**: run 2+3+10 with different seeds/params under the CPU budget, keep the best.

**Chosen plan**: (2)+(1)+(10): incremental-evaluation tabu search on the 89-bit half-skew space (guaranteed
C_odd = +-1) combined with iterated local search / restarts, and a full-space tabu search as a control.
Fast C implementation, best sequence flushed to disk on every improvement, final answer verified.
