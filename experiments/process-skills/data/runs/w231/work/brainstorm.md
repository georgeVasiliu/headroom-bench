# intercal — Latin square of order 20 with many intercalates

Goal: maximize #{(r1<r2,c1<c2) : L[r1][c1]=L[r2][c2], L[r1][c2]=L[r2][c1]}.

Key facts derived:
* For rows i<j let s_ij = pi_j^{-1} pi_i (pi_r = row r as permutation col->symbol).
  #intercalates between rows i,j = #2-cycles of s_ij.  Also s_ij has no fixed point.
  Total I = sum_{i<j} cyc2(s_ij) <= C(n,2)*n/2 = n^2(n-1)/4 (=1900 for n=20).
* Equality needs every s_ij to be a fixed-point-free involution => the rows form an
  elementary abelian 2-group acting regularly => n must be a power of 2. So 1900 unreachable.
* Group table of order n: I = (#involutions)*n^2/4. Best order-20 groups: D_20 and D_5xC_2
  have 11 involutions -> 1100.
* Doubling family rows=(a,x), a in [m], x in Z2, L[(a,x)][(b,y)] = (f(a,b), x+y):
  I = m^2 + 8*I(f)  (f = Latin square of order m). For n=20, m=10: I = 100 + 8*I(f10).
  D_5 (I=125) gives 1100.
* Order-10 upper bound: rows pairwise at max form a 2-group acting semiregularly, so cliques
  of the "t=5" graph have size <=2 => at most 25 such pairs (Mantel) => I(f10) <= 25*5+20*4 = 205.
  If I(f10)=150 -> order 20 gives 1300. This is the most promising lever.

# Ten approaches
1. Local search / simulated annealing directly on order-20 Latin squares, moves = swap two rows
   on a union of cycles of s_ij (Latin-preserving "2-row trade"), and the column dual. Start from
   D_20 group table (1100). Incremental scoring.
2. Same annealing but on order-10 squares maximizing I(f), then lift by doubling: I = 100+8*I(f).
   Small search space, fast, and gives a guaranteed order-20 square.
3. Anneal order-20 starting from the doubling of the best order-10 square (warm start).
4. Search over "cocycle" families L[(a,x)][(b,y)] = (f(a,b), x+y+B(a,b)): proven I = m^2+8I(f),
   independent of B (B != 0 only hurts), so reduces to (2).
5. Semidirect family L[(a,v)][(b,w)] = (a+sigma_v(b), v+w): shown to have intercalates only inside
   (v,w) blocks => I <= 100 for n=20. Reject.
6. General 2-layer L[(a,x)][(b,y)] = (F_x(a,b), y+...): very restrictive Latin condition; skip
   unless (2) stalls.
7. Non-group quasigroups: try "S_3-like" small-order squares (n=6) as base and lift; also try
   known order-10 candidates from literature (D_5=125).
8. 3x3/6-cell Latin trades as extra moves to escape local optima of (1).
9. Randomized row-by-row construction (bipartite matching + backtracking) to get diverse starting
   squares, then anneal (1).
10. Upper-bound-guided search: maximize sum of cyc2 but with restarts/reheats; keep global best.

Plan: implement (1)+(2)+(3) in C with incremental scoring, run within budget, verify with
verify.py, keep best in solution.txt.
