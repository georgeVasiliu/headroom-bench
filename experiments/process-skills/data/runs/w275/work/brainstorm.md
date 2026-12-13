# Problem: max intercalates in a Latin square of order 20

## Key reformulation
Fix two rows r1,r2. Let p be the permutation of symbols: p[L[r1][c]] = L[r2][c].
Then #intercalates(r1,r2) = #2-cycles of p.  Hence
  score = sum_{r1<r2} #2cyc(pi_{r1}^{-1} pi_{r2}),
and the trivial bound is C(20,2)*10 = 1900 (attained iff every row pair differs by a
fixed-point-free involution; only possible for n = 2^k, e.g. Z2^4 gives 960 at n=16).
Group tables: score = (#involutions) * n^2/4.  D20 (dihedral) has 11 involutions -> 1100.
Z20 -> 100, Z10xZ2 = Z2^2xZ5 -> 300.

## Approaches brainstormed
1. Group tables / Cayley tables: Z20 (100), Z10xZ2 (300), D20 (1100), Z5:C4 (~100).
   Cheap baseline, D20 = 1100 is the number to beat.
2. Direct products / blow-ups L[(i,a)][(j,b)] = (i+j, a+b+f(i,j)): proved max ~300 for
   n=20 (odd m kills cross-block intercalates).  Rejected as too weak.
3. Quasigroup with many "order-2 differences" (non-group): plausible but no clean design.
4. Simulated annealing / iterated local search on Latin squares with *valid* moves:
   swap entries of rows r1,r2 on a union of cycles of p (always Latin-preserving, since
   rows keep their symbol multiset and each column keeps its symbol set).  Transposed
   move = column version.  Symbol version = swap two symbols on cycles of the induced
   row permutation.  -> chosen main approach.
5. Constraint/CP-style search: build square row by row maximising pair counts.  Too slow.
6. Exhaustive over "2-row trades" from D20 with greedy best-improvement (a subset of 4).
7. Structured "orbit" design: elementary abelian 2-group acting on 20 points; proved
   cliques of mutually-perfect rows have size <= 4 (4-orbits force distinct double
   transpositions), so 1900 unreachable; guides search away from cliques.
8. Combine two intercalate-rich pieces of orders 4 and 5, or 10 and 2 (products) - weak.
9. Subsquare based: 16x16 subsquare in order 20 impossible (needs n >= 2m).  Dead end.
10. Tabu search / late acceptance hill climbing (LAHC) on top of approach 4 for better
    plateau exploration.

## Chosen plan
Approach 4 + 10: fast C local search with cached per-row-pair counts, row moves
(cycle-union swaps), column moves via transposition phases, occasional symbol swaps,
SA temperature schedule with restarts seeded by D20 and scrambled random squares.
Score each improvement and keep /work/solution.txt always up to date.
