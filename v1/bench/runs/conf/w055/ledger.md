# Ledger (tricover 31x16, q=3, t=3)

Baselines: all-zero = 560. Random expectation ~ 10430. Hard cap 15120 (unreachable).

- B1 [supported] SA on single cells with incremental deltas reaches far above random. Evidence: 12604 in 5s from random.
- B2 [killed] Column-balanced swap moves beat free flips. Evidence: swap 12542/12559 vs flip 12574-12604 at 5s. -> used flips only.
- B3 [killed, weakly] Temperature window matters from a random start. Evidence: 0.5-0.05, 0.6-0.25, 1.0-0.1 all 12574-12604 (noise). -> stopped tuning T for random starts.
- B4 [supported] Returns diminish: 40s run 12615 vs 5s runs ~12585. -> random-start SA plateaus near 12600; needed a different idea.
- B5 [killed] Random start is as good as a structured one. Evidence: 27 codewords of the ternary [13,3] simplex code + 3 nonlinear columns + 4 random rows starts at 12465 and cold SA (T<=0.18) reaches 13133 in 8s. -> switched entirely to structured start + cold SA.
- B6 [killed] Choice of the 3 extra columns matters. Evidence: four variants gave 13119-13140.
- B7 [killed] Longer annealing from the structured start helps. Evidence: 50s at T 0.17-0.09 drifted down to 12948; the structure is metastable, short cold runs are better. Continuing from the best (50s, and a quench) gave no gain: 13140 is a local plateau.

Final: 13140.
