# 10 approaches to max-intercalate Latin square of order 20

Framing: fix row 0 = identity permutation; rows are permutations s_r with
column-orthogonality (for each column c, r -> s_r(c) is a bijection).
Intercalates = sum over row pairs {i,j} of #2-cycles(s_j^{-1} s_i).
For a row pair the "difference" is a derangement, so <= n/2 = 10 intercalates per pair;
upper bound 190*10 = 1900, attained iff n is a power of 2 (elementary abelian 2-group).

1. Group tables. Intercalates = (#involutions) * (n/2)^2. For order 20: D20 and D10xZ2 have 11
   involutions -> 1100. Z20/Z5:Z4 -> 100, Z2xZ10 -> 300. Baseline 1100.
2. Clique/Turan bound: no K5 in the "difference is FPF involution" graph (else elementary abelian
   2-group of order >= 5 dividing 20, impossible). Turan K5-free on 20 vertices -> <=150 edges
   -> <=1500 plus leftovers. Suggests target structure = complete 4-partite difference graph
   (4 groups of 5 rows, all cross-group differences FPF involutions).
3. Local search (simulated annealing / hill climb) on Latin squares with cycle-trade moves:
   for rows r1,r2 take a cycle of pi = pos[r2][L[r1]] and swap the two rows' entries on that
   cycle (valid: multiset of symbols preserved per row and per column). Delta only affects the
   37 row pairs touching r1,r2 -> fast incremental evaluation. Seed with D20 (1100).
4. Same but with column-cycle trades (transpose view) and random restarts / perturbations.
5. Build the complete-4-partite-difference-graph square directly by constraint search
   (backtracking on permutations with prescribed difference structure).
6. Inflation / direct products: I(L x M) = I(L)*I(M); gives 4x5 -> 12*I(Q5), 2x10 -> I(Q10).
   Only useful if the small factor is intercalate rich; likely < 1100. Use as sanity checks.
7. Medial (affine) quasigroups L = a(x)+b(y)+c over abelian group A of order 20: count governed
   by 2-torsion; gives <=300. Rules out this family.
8. Quasigroup search: rows = 20 permutations, all FPF involutions (a "perfect 1-factorization"
   style structure, exists e.g. n=6). Gives >=10 per row-0 pair; combine with structure search.
9. Exact/heuristic branch and bound over "difference graph" adjacency matrices consistent with
   Latin constraints; use as upper-bound estimate rather than construction.
10. Genetic algorithm: population of Latin squares, crossover by taking rows from parents and
    repairing Latin-ness by cycle trades; fitness = intercalate count.

Chosen plan: #3 (annealing with cycle trades) seeded from #1 (D20 = 1100), with #5/#2 reasoning
to guide if the search stalls; keep best solution.txt updated after every improvement.
