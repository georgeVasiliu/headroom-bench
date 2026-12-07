# Brainstorm: 31 x 16 ternary array, maximise covered strength-3 combinations

Context: a full covering array CA(N;3,16,3) needs well over 31 rows, so 15120 is unreachable. Random gives ~18.6/27 per triple (~10400).

1. Single-cell simulated annealing with incremental count table (105 affected triples per move).
2. Linear code start: 27 codewords of a [k,3] ternary code (columns = points of PG(2,3)), plus 4 free rows; dependent triples get only 9.
3. Nonlinear extension: columns as functions on F_3^3 (quadratics) to exceed 13 projective points, then local search.
4. Greedy row-by-row construction (density method): each new row maximises newly covered combos.
5. Greedy + post-optimisation (SA started from greedy).
6. Group-developed arrays: cyclic group of order 31 acting on rows (31 is prime!) or on columns, SA over the starter vector only.
7. Column-wise construction: add columns one at a time, each optimised against prior ones.
8. Tabu search on uncovered combinations (pick an uncovered combo, fix it with the cheapest row).
9. Row-level moves: replace a whole row by best row found via coordinate descent.
10. Recursive/product constructions from small optimal arrays (e.g. CA(33;3,6,3)) with column duplication via perfect hash families.

Pick: 1 (SA with incremental deltas, numpy-vectorised), since the budget is small, the objective is a smooth count, and the move delta is cheap. Random start; optionally reheat from the best.
