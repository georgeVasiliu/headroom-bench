# Brainstorm: Latin square order 20, maximise intercalates

Key reformulation: for a row pair (r1,r2) the columns give pairs (L[r1][c],L[r2][c]) forming a
permutation pi of the 20 symbols.  Intercalates on that row pair = number of 2-cycles of pi.
Max 10 per row pair (190 pairs) => absolute bound 1900.  Same statement holds for column pairs
and for symbol pairs.

If row 0 is the identity permutation (col->symbol), the Latin condition = the 20 permutations are
sharply transitive, i.e. every pi_ij = s_i^{-1}s_j is a derangement.

Approaches brainstormed:
1. Group tables: intercalates = n^2 * (#involutions)/4.  Z20:100, Z10xZ2:300, Dic5:500,
   D10 (order 20 dihedral, 11 involutions): 1100  <-- verified best simple construction.
2. Direct product / inflation of order-4 (Z2^2) with order-5, or order-2 with order-10:
   intercalates confined to blocks; at most ~600.  Bad.
3. Affine quasigroups over Z5 x Z2^2 (any automorphism twist / cocycle): the additive Z5
   coordinate limits every row pair to <=4 two-cycles; <=600.  Bad.
4. Elementary abelian 2-group of order 32 acting on 20 points: every quotient is an involution,
   BUT sharp transitivity impossible (point orbits have power-of-2 size <=16 < 20).  Proves 1900
   unreachable; motivates "nearly 2-group" designs.
5. Simulated annealing on the space of Latin squares using Kempe chain switches (colour swaps on
   alternating cycles in the row-column bipartite graph; and the row/column analogues).  These
   preserve the Latin property, length-2 cycles are exactly intercalates (no-ops).
6. Incremental evaluation: keep per-row-pair 2-cycle counts, only recompute pairs touching a
   modified row -> ~5x faster than full recount.
7. Exhaustive/heuristic check of small orders (n=6: 9408 reduced squares) to learn whether group
   tables are optimal (informs whether 1100 is likely the true max).
8. Big-neighbourhood search: freeze a subset of rows and re-optimise the rest (partial Latin
   square completion).
9. Tabu search / late acceptance hill climbing instead of pure SA to avoid cycling.
10. Structured "almost group" quasigroups (loops with many involutions, e.g. small loops with
    twisted multiplications) as alternative seeds for the annealer.

Chosen plan: (5)+(6) in C, seeded from D10 and from randomised Kempe walks, with (9) as a polish,
and (7) as a sanity check on whether group tables are optimal.
