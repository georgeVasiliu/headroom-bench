# Approaches to maximise intercalates in a Latin square of order 20

Key identity: #intercalates = sum over row pairs {r1,r2} of #2-cycles of the
permutation sigma = L[r2] o L[r1]^{-1} (a derangement because the square is Latin).
So I = sum_{r1<r2} cyc2(L[r2] L[r1]^{-1}). Upper bound C(n,2)*floor(n/2) = 1900 (n=20).

1. Group table of an abelian/non-abelian group: I = k*n^2/4, k = #involutions.
   Z_2^2 x Z_5 -> 300.  Dihedral D_10 (order 20) has 11 involutions -> 1100.
2. Direct product formula (derived & checked): for L = A (x) B,
   I = a^2 I(B) + b^2 I(A) + 4 I(A) I(B).
   20 = 10(x)2 -> I = 100 + 8 I(10);  20 = 4(x)5 -> 300 + 64 I(5);  20=2(x)2(x)5.
   So need a good order-10 square; order 5 can contribute at most 10 (derangements
   of 5 elements have at most one 2-cycle).
3. "Doubling" / block family L[(i,p)][(j,q)] = (A[i][j], p xor q xor g(i,j)):
   I = m^2 + 8*#{A-intercalates with the 2-cocycle condition delta g = 0}; the
   g-twist can only switch 8 -> 0 per A-intercalate, so max = m^2 + 8 I(A).
4. Medial quasigroups x*y = phi(x)+psi(y): only ~30 intercalates. Bad.
5. Block size 4 (Klein blocks, quotient order 5): 300 + 64 I(5) <= 940. Bad.
6. Theory of the "involution graph" (edge = relative permutation is a fixed-point
   free involution): triangles/cliques force commuting edge-disjoint involutions,
   i.e. an elementary abelian 2-group acting freely, so clique size <= largest
   2-power dividing n (=4 for n=20, =2 for n=10). Turan bounds give I <= 1820 (n=20)
   and I <= 185 (n=10, K_3-free, D_5 attains the 25-edge maximum there).
7. Simulated annealing on the Latin square itself with "cycle switch" moves:
   for rows r1,r2 take a cycle of sigma=L[r2]L[r1]^{-1}; swapping the two rows'
   entries on the columns of that cycle keeps the square Latin (and reverses that
   cycle of sigma). Same for columns. Incremental score update.
8. Greedy row-by-row construction: build rows one at a time, each new row chosen
   (assignment problem) to maximise intercalates with earlier rows.
9. Enumerate all reduced Latin squares of small order (5,6,7) to calibrate the
   true optimum vs. the bounds, then extrapolate the structure.
10. Iterated doubling: best order-10 square -> order 20 (100+8 I(10)); also
    anneal the order-20 square obtained that way, and try annealing order 10 and
    re-doubling several times (search over the odd part).

Plan: build D_10 (1100) as a safe baseline, anneal order 10 to maximise I(10),
lift by doubling, then anneal order 20 directly.
