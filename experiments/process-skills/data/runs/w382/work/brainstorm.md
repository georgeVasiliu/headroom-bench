# acorr (n=178 LABS, minimize E = sum C_k^2). Score = floor(1.5842e10/E) = 1e6 * merit factor F.

Ten approaches:
1. **Plain steepest descent from random starts** — simple, but gets trapped in local minima around F~6-7. Use as a baseline/polisher.
2. **Simulated annealing on single-spin flips with O(n) incremental delta** — classic LABS SA. Works but needs careful cooling; ~10^8 proposals possible.
3. **Tabu search over full flip neighbourhood (Halim/Yap/Brest style)** — the state-of-the-art simple method for LABS; full O(n^2) scan per step, tabu tenure + aspiration, restarts on stagnation. Very likely to reach best-known energies for n=178.
4. **Iterated local search / random-restart hill climbing with "kicks"** (flip k random bits when stuck). Cheap, decent, easy to hybridize.
5. **Memetic algorithm (population + crossover on ±1 strings + local search)** — strong in literature but expensive; a light version (population of 10-20, uniform crossover + tabu polish) could add diversity.
6. **Reactive/parameter-adaptive tabu (tenure tuned online)** — variation of 3, small extra gain.
7. **Constructive seeds (Legendre/m-sequence/Rudin-Shapiro, rotated & truncated/padded to 178) + local search** — good deterministic starting points (F~6-9 for Legendre), then tabu.
8. **Spin-glass / branch-and-bound style exact-ish search (e.g. meet-in-the-middle over halves)** — 2^89 too big; partial B&B only useful to prove optimality of small n. Reject as main method.
9. **FFT/convolution-based delta for whole neighbourhood** — computes all n deltas as correlations; asymptotically faster but n=178 small, constant factors favour direct loops. Reject.
10. **Hybrid: multi-restart tabu (approach 3) + long-run best-seed continuation + final steepest-descent polish + parallel independent seeds** — pick this: max steps per CPU-second, keeps best-so-far on disk.

**Chosen: approach 10/3.** C implementation, padded array (no bounds checks), incremental C_k and E updates,
full-neighbourhood tabu with randomized scan order, aspiration, tenure ~ 8-14, stagnation restarts,
and continuous writing of the best sequence found to /work/solution.txt.
