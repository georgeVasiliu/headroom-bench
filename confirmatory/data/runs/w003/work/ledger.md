# Ledger — acorr (n=178, minimise E = sum C_k^2, score = floor(15842000000/E))

Baseline: all-plus, E = 1864195, SCORE 8498.

Final: E = 2513 (F = n^2/(2E) = 6.304), SCORE 6304019.

Beliefs:
1. supported — stochastic local search reaches F>=8. KILLED as stated: best over ~150 CPU s of
   SA (2.4e8 flips, many schedules), tabu (5e5 moves), memetic GA (1e4 children), and
   exhaustive 8..16-flip Gray-code subset descent is E=2513 (F=6.30); random-start SA plateaus
   at E~3040 (F=5.2) regardless of schedule length.
2. killed — 1-flip descent alone gives F>=7: random-restart 1-flip descent tops out ~F=5;
   only the Legendre start reaches F=6.3.
3. supported — incremental O(n) delta gives ~4e6 SA flips/s, ~900 k=12-subset descents/s.
   (Two real bugs found & fixed: Gray-code undo, and best-mask must be t^(t>>1), not t.)
4. supported — Legendre (truncated, all rotations, p<400) + 1-flip + k=8 subset polish gives
   the global best found, E=2513; beats every random-start search by a wide margin.
5. killed — full-neighbourhood tabu beats SA per second: 24k moves/s, no gain over 2513.
6. open — larger perturbations (up to 60 flips) + 12-opt descent do not escape the 2513 basin.
