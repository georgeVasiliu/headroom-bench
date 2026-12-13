# Brainstorm: Latin square order 20, max intercalates

Reformulation. Intercalates between rows r<s = number of 2-cycles of sigma = pi_s^{-1} pi_r,
where pi_r(c)=L[r][c]. All such sigma are derangements (Latin property), so t(sigma)<=10,
hence I <= C(20,2)*10 = 1900. Equality forces every quotient to be a fixed-point-free
involution, i.e. the rows generate an elementary abelian 2-group => n must be a power of 2.
So 1900 is unreachable for n=20.

Group Cayley tables: I = (n/2) * (#involutions) * (n/2).  Dihedral D_10 (order 20) has 11
involutions => 1100.  Z2xZ10 => 300, Z20 => 100, Z4xZ5 => 100.  So 1100 is the best group.

Approaches considered:
1. Cyclic square: 100. Bad.
2. Best Cayley table (dihedral D_10): 1100. Good baseline.
3. Direct product / inflation of V4 with order-5 square: ~300-420. Bad.
4. 1-factorization view: take 19 edge-disjoint perfect matchings (1-factorization of K20)
   plus identity row; then I = 19*10 + 2*sum_{i<j} #(4-cycles in F_i u F_j). Max 1900,
   needs every pair of factors to give 5 C4's = impossible (forces 2-group).
5. Non-associative loop Cayley table with many fixed-point-free involutive left translations.
6. Simulated annealing / local search over Latin squares with "cycle switch" trades
   (pick 2 rows, a cycle of length>=3 of the relative permutation, swap the two rows'
   entries on that cycle) + intercalate switches. Incremental delta evaluation.
7. Enumerate small cases (n=6: all reduced Latin squares) to learn whether dihedral-type
   is optimal or non-group squares win.
8. Random restart local search from many different group tables and random Latin squares.
9. Algebraic: quasigroup from Z_2^2 x Z_5 with twisted multiplication table.
10. Exact/heuristic search over sets of 20 permutations with pairwise derangement quotients
    (row-by-row construction / MOLS-like).

Chosen: (6) with (2) as seed, after checking (7) to calibrate. Baseline 1100 from D_10.
