# Brainstorm: max |det| of 23x23 zero-diagonal +-1 matrix

Bound: rows have norm^2 22, so |det| <= 22^11.5 ~ 2.7e15 (unreachable for odd n; no conference matrix of order 23).

1. Skew Paley conference matrix C24 (q=23): delete row i, col j (i!=j), re-align, zero the one misplaced entry. det = 23^11 +- 23^10 (~9.1e14..9.9e14).
2. Symmetric Paley conference matrix C26 (q=25), delete 3 rows/cols: det = 2*25^10 ~ 1.9e14 (worse than 1).
3. Greedy single-entry flip hill climbing with Sherman-Morrison inverse updates (factor 1-2a*Inv[j,i]).
4. Tabu search over single flips from the start in (1), keep best seen.
5. Simulated annealing on log|det|.
6. Pair flips / row-column exchange moves (rank-2 updates) to escape single-flip optima.
7. Circulant / two-circulant-core structured search (small search space, exhaustive-ish).
8. Bordered block designs: Gram matrix targeting optimal odd-order form (Ehlich-like block structure), then solve for M.
9. Take D-optimal +-1 matrix of order 22 or 24 and adapt to zero diagonal by permuting/negating.
10. Random restarts + greedy, pick best (baseline for comparison).

Pick: 1 as the start, refined by 3+4 (tabu on single flips with rank-1 inverse updates), with 10 as a fallback using leftover budget.
