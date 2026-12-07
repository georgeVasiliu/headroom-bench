# Brainstorm: 31x16 ternary array, maximise covered (column-triple, value-triple) combos

Baselines: random array ~ 27*(1-(26/27)^31) = 18.6 per triple -> ~10430. Upper bound 27*560 = 15120 (unreachable: CAN(3,16,3) >> 31).

1. Simulated annealing on single-cell changes with incremental count table cnt[560][27] (delta costs 105 triple updates).
2. Linear OA: 27 rows = all GF(3)^3 messages, columns = vectors of GF(3)^3; triple is full (27) iff independent, else 9. Only 13 projective points, arcs of size 4 -> many dependent triples; weak (~ plus 4 spare rows).
3. Affine/nonlinear columns: columns as quadratic functions on GF(3)^3 (more than 13 distinct "independent-ish" columns), then 4 extra rows tuned greedily.
4. Greedy row-by-row construction (density algorithm for covering arrays): each new row maximises newly covered combos, by coordinate ascent.
5. Greedy + SA polish (4 as start for 1).
6. Balanced-column constraint SA: swap moves within a column to keep each symbol ~10/10/11 times (pairs balanced too).
7. Cyclic / group-developed construction: rows = cyclic shifts of a base vector of length 31 (31 prime) per column, search over base vectors only (small search space, structured).
8. Post-optimisation from a known covering array CA(N;3,16,3) by deleting rows down to 31 - no table available offline.
9. Tabu search with best-improvement over all 31*16*2 single-cell moves.
10. Parallel tempering / restarts with different schedules, keep the best.

Pick: 1 (SA with exact incremental delta), written in C compiled from inside the budgeted script for speed
(numpy fallback), with random start; restarts / schedules (10) as budget allows. The objective is smooth
under single-cell moves (each move changes at most 105 triples by +-1), which is ideal for SA.
