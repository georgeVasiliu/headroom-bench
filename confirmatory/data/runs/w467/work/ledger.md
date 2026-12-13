# Ledger (apdisc)

- B1: "Alternating (+-+-...) is optimal." **KILLED** — it is optimal for d=1 but every even d sees a constant subsequence: E=13,817,483 (score 72).
- B2: "E is a quadratic form E = C + x^T W x with W_ij = sum_{d|gcd(i,j)}(floor(650/d)-max(i,j)/d+1), C = sum_d K_d(K_d+1)/2 = 347929." **SUPPORTED** — matches brute-force on all tested sequences; gives O(N) flip updates and exact deltas (ΔE = -4 x_i g_i + 4 M_ii).
- B3: "Thue-Morse shifted, x_i = t_{i-1}, is a strong seed." **SUPPORTED** — E=80,171 (all powers of 2 give minimal per-d energy); plain t_i is terrible (1.1M).
- B4: "Periodic sequences (any period <= 20) contain good solutions." **KILLED** — best periodic is p=16 with E=31,327, far above search results; good solutions are aperiodic/hierarchical.
- B5: "Single-flip SA can polish a window-optimal solution." **KILLED** — 169M Metropolis flips from E=7303 gave zero improvement; needs subset/window moves.
- B6: "Window moves (optimise all 2^B flips inside a B=12 window, dirty-queue after perturbation) drive the gains." **SUPPORTED** — 80171 -> 10875 (sweeps) -> 7487 (ILS) -> 7303 -> 6927 (lazy window ILS).
