# intercal — max intercalates in Latin square of order 20

Facts established by thought:
- Bound: for rows r<s the permutation pi = P_s P_r^{-1} (P_r = row r as a permutation of symbols)
  has t_{rs} = #transpositions(pi) <= n/2 = 10.  So T <= C(20,2)*10 = 1900.
- Equality needs every row pair to differ by a fixed-point-free involution => rows form a set of
  permutations whose quotients are FPF involutions.  Analysis: if rows 0,1,r,s,t all pairwise good,
  the induced permutations on the 10 transpositions of P_1 must be pairwise "complementary", giving a
  contradiction for >= 5 extra rows.  So 1900 is IMPOSSIBLE for n=20 (n not a power of 2).
- Group tables: T = 100 * #involutions.  max over groups of order 20 = 11 involutions (D_10, Dic_5)
  => 1100.
- Direct product L=A(x)B has T = int(A)int(B) + int(A) m_B^2 + m_A^2 int(B).  For 4x5 and 2x10
  products this gives only 300 / ~225, so products are bad.
- Equivalent view: for each symbol a let sigma_a : rows->cols.  Latin <=> each row gets all columns.
  T = sum_{a<b} #transpositions(sigma_b sigma_a^{-1}); also T = sum over symbol pairs of
  2*(#4-cycles in matching union) when all sigma are involutions (1-factorization view).

# 10 approaches
1. Simulated annealing on Latin squares with row-cycle / column-cycle / symbol-cycle moves
   (these are the standard ergodic "cycle switch" moves; incremental evaluation O(n^2)).
2. Iterated local search / tabu search on the same move set with restarts from best.
3. Start from group tables (D_10 = 1100) and hill-climb with cycle switches.
4. Start from a Z_2^4 (order 16) square embedded in a 20x20 square (960 + extras) and complete.
5. Search over "1-factorization type" Latin squares (all sigma_b involutions); objective
   T = 190 + 2*sum of 4-cycle counts of matching unions.
6. Generalized direct product with a k x k array of small Latin squares; optimize the block squares
   (order 5/4 blocks) - analyzed to give <= ~300, low priority.
7. Build quasigroups (loops) with many elements whose left translation is a FPF involution;
   a loop with 19 such elements gives 19 perfect row pairs, then hill climb.
8. Local search restricted to a "good-pair graph" design: choose a K_6-free good-pair graph with many
   edges (Turan ~140 edges) and try to realize it.
9. Randomized greedy row-by-row construction of the square maximizing transposition counts, then
   repair/hill climb.
10. Exact/flip-based improvement: for each pair of rows, try to force t_{rs} up by local 3-row
    trades (3x3 Latin trades) which are the elementary moves not preserving intercalate count.

Chosen plan: (1)+(3)+(2) first — fast SA with incremental evaluation from several structured starts,
plus (4)/(7) as alternative starts.  Keep best square in /work/solution.txt at all times.
