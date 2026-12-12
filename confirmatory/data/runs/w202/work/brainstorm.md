# Problem: length-178 binary sequence minimising sum of squared aperiodic autocorrelations (LABS)

Score = floor(1.5842e10 / E) = 1e6 * merit factor (approximately), where merit factor F = N^2/(2E).
All-ones gives E = 1 885 109 (score ~8403). A random sequence gives E ~ N^2/2 = 15842 (score ~1e6).
Known ground states have merit factors F ~ 8-10, so target E ~ 1600-2000, score ~ 8-10e6.

## Approaches brainstormed
1. **Closed-form constructions**: all-ones, Barker, Rudin-Shapiro, Legendre (rotated), m-sequences,
   chirp-like.  Fast to try, merit factor ~6 at best for Legendre (F=6.34 asymptotically) -> E~2500.
   Good as a *seed* only.
2. **Random search / steepest-descent hill climbing** from random starts: finds F~4-5, weak but fast.
3. **Simulated annealing** with incremental delta-E evaluation (O(N) per flip).  Decent, but needs
   long schedules.
4. **Tabu search on the full 178-bit space** (lssOrel style: tabu on flipped bits, aspiration on new
   global best, restarts on stagnation).  Strong baseline, F ~ 8.
5. **Tabu search restricted to skew-symmetric sequences** (a_{N+1-i} = (-1)^i a_i, N even): only 89 free
   bits, *all even-shift autocorrelations vanish identically*, C_1 = +-1 forced.  Literature says ground
   states of LABS for even N are skew-symmetric, so this subspace contains (conjecturally) the optimum and
   halves the search space.  => MAIN APPROACH.
6. **Memetic / genetic algorithm** (population of sequences, uniform crossover + tabu-search local
   improvement).  Better than plain tabu but ~5-10x slower per solution; not affordable in 240 CPU s.
7. **Self-avoiding walk (Bošković)**: memory of visited solutions, always move to best unvisited
   neighbour.  Equivalent in spirit to tabu-on-bits, slightly more memory.
8. **Exact branch & bound / sphere decoding / SAT**: only feasible for N <= ~40; can be used to
   validate the local search on small N but not at N=178.
9. **Iterated local search / basin hopping**: tabu or descent + random k-bit kicks, accept if better.
10. **Algebraic/skew + Legendre hybrids**: build skew-symmetric sequences from rotated Legendre prefixes
    of odd length 89, then tabu-optimise.  Cheap seeds, marginal gain.
11. **Bit-pair moves / larger neighbourhoods** inside tabu search (2-flip neighbourhoods).
12. **FFT/convolution-based bulk evaluation** of all flip-deltas: O(N^2) is already cheap at N=178
    (31684 mults/iteration); no need for FFT.

## Chosen plan
Approach 5 (skew-symmetric tabu search) as the workhorse, with approach 4 (full-space tabu, seeded with
the skew optimum) as a final polish/hedge.  Key facts used:
 * delta E for a single flip p: 4(N-1) - 4*D_p with D_p = a_p * sum_{j!=p} a_j C_{|p-j|};
   flipping a skew pair {p, N+1-p} costs  dE_p + dE_q - 8 + 8*a_p*a_q*C_{|p-q|}.
 * E is recomputed from C after each move (O(N)) to avoid drift; C is updated incrementally in O(N).
 * time-budgeted loop with restarts on stagnation, best sequence written to disk on every improvement.
