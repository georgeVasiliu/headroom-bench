# Ledger — acorr (LABS, n=178)

Score = floor(1.5842e10 / E). Baseline all-+ : E=1861525, score 8498.

Beliefs:
1. (open) This is the LABS problem; best known energies for n~178 give merit factor F=n^2/(2E) ~ 8-9.5, i.e. E ~ 1670-1980, score ~ 8-9.5e6. Load-bearing: sets the target.
2. (open) A plain incremental tabu search in C (O(n^2) per iteration) run for ~200 CPU-seconds reaches E within a few % of best known for n=178. Load-bearing: if false, need FFT/bit-parallel or structured search.
3. (open) Unrestricted search is fine; skew-symmetric/near-skew structure is not needed for even n=178. (Skew symmetry impossible for even n; near-skew could still help.)
4. (open) dE for a flip can be computed as dE_i = -4 a_i R_i + 4|2i-n-1| + 16 c_i with R_i = sum_{j!=i} a_j C_|i-j|, c_i = #k with a_{i+k}==a_{i-k}. Cost ~n^2/2 mult-adds per full neighborhood.

## Round 1 results
- B1 supported: target E~1800-2000 (F~8.5) for n=178; baseline all-+ = 1.86e6.
- B2 KILLED: plain unrestricted tabu (O(n^2)/iter, ~190k iter/s) plateaus at E~2880 after 1.3M iters; n=60 calibration gave E=246 vs optimum 174 => metaheuristic weak, not just CPU-starved.
- B3 KILLED (helps!): skew-symmetric length-179 truncated to 178 (90 free bits) reaches E=2489 in 6s vs 2881 unrestricted. Family kept: a_{90+i}=(-1)^i a_{90-i}.
- B4 supported: pair-flip delta formula verified (incl. degenerate |p-q|=k correction and O(1) cross-term X = C_D - a_p a_q + alt-sums).
