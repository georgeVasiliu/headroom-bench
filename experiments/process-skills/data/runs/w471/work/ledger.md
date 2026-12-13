# Ledger — acorr (n=178, minimise E = sum C_k^2, score = floor(15842000000/E))

Score = 1e6 * merit factor F, F = n^2/(2E). All-ones baseline E=1861861? (sum j^2) -> score ~8490.

| id | belief | status | evidence |
|----|--------|--------|----------|
| B1 | Random/TS search reaches E far below all-ones baseline (score >> 8490) | open | |
| B2 | Skew-symmetric restriction (89 free vars) beats general 178-bit search at n=178 in our budget | open | |
| B3 | Tabu search (full move scan) beats plain simulated annealing at our iteration counts | open | |
| B4 | Reachable E in ~200 CPU-s is ~2000-3000 (F ~ 5.3-7.9); E<=2000 is a stretch goal | open | |
| B5 | Seeding from Legendre/rotated construction beats random restarts | open | |
| B6 | Tenure/stall tuning matters less than raw iteration count | open | |
