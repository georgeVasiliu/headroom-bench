# Brainstorm: Latin square of order 20 with many intercalates

Score = sum over row pairs of #2-cycles of the "difference" permutation.
Key fact: if rows are permutations p_i (row 0 = identity after isotopy), then the
number of intercalates between rows i,j equals the number of transpositions in
p_j p_i^{-1}.  Since p_j p_i^{-1} must be a derangement (Latin property), each pair
contributes at most n/2 = 10.  Hence score <= C(20,2)*10 = 1900, with equality iff
every row-difference is a fixed-point-free involution (only possible for n = 2^k).
Intercalate counts are isotopy invariants (row/col/symbol permutations).

Approaches:
1. Group tables: Cayley table of a group of order 20.  Score = (#involutions)*n^2/4.
   Z_2 x D_10 has 13 involutions -> 1300.  (D_20 has 11 -> 1100, C10xC2 3 -> 300.)
   Best possible among groups.
2. Direct product L_a (x) L_b with a*b=20: I = a^2 I(L_b) + b^2 I(L_a) + 4 I(L_a) I(L_b).
   With a=2,b=10: 8*I(10)+100.  So a good order-10 square amplifies 8x.
   With a=4,b=5: 64*I(5)+300.
3. Exhaustive enumeration of reduced Latin squares of small order (5, 6) to learn the
   true maxima I(5), I(6) and the shape of optimal squares; use as building blocks.
4. Local search (simulated annealing) on order 10 directly (cheap), then amplify via
   product with Z_2.
5. Local search on order 20 with k-row "trades": pick k rows, the available symbol sets
   per column form a k-regular bipartite graph; re-decompose into k perfect matchings.
   Keeps Latin property, big move set, cheap delta evaluation.
6. Same, restricted to k=2 (2-row trades, includes intercalate switches) - very fast.
7. Random isotopies (row/col/symbol relabellings) interleaved with trades to escape
   local optima; score invariant so this is free exploration.
8. Twisted families: L[(a,i)][(b,j)] = (a+b, sigma_b(i)+j), a in Z_2^2, i in Z_5 -
   analyse symbolically which sigma_b give many intercalates; specialise.
9. "Near 2-group" designs: sets of 20 permutations whose pairwise quotients are mostly
   fixed-point-free involutions (max clique of mutually-compatible rows is 4, since
   orbits must have size 2^k dividing 20).  Try to build rows as products.
10. Simulated annealing on a quasigroup table with fixed Latin constraint via "cycle
    switches" in the 1-factorisation picture (orthogonal 1-factorisations of K_{20,20}).

Chosen plan: (a) instant 1300 baseline from Z_2 x D_10; (b) exhaustive I(5), I(6) for
insight; (c) SA on order 10 with k-row trades, amplify by product with Z_2;
(d) SA on order 20 directly with k-row trades (k=2,3,4) seeded from the best known.
