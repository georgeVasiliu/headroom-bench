# intercal — Latin square order 20, maximise intercalates

Facts. For rows r1<r2 the intercalates supported on that row pair are exactly the
2-cycles of pi = sigma_{r2} sigma_{r1}^{-1} (sigma_r = row r as permutation of symbols,
column -> symbol). Hence per row pair <= n/2 = 10, so total <= C(20,2)*10 = 1900.
Equality forces all row quotients to be fixed-point-free involutions => rows form an
elementary abelian 2-group acting regularly => n must be a power of 2. For n=2^k,
the group table of Z_2^k attains 1900 (n=16 -> 960). n=20 is not a power of 2.

For a group table of a group G the count is inv(G)*n^2/4 where inv(G)=#elements of order 2.
Z_20: 1*100=100. Z_2xZ_10, Z_2^2xZ_5: 3*100=300. D_20: 11*100=1100 (verified).
Best group is D_20 -> 1100. Need non-group squares to do better.

## 10 approaches

1. **Group tables** (Cayley tables of the 5 groups of order 20). Cheap; D_20 gives 1100. Ceiling.
2. **Direct products / inflations**: L[(a,i)][(b,j)] = (a+b, f(i,j)) with f a Latin square of
   order 10 or 5 (orders 4x5 or 2x10). Gives at most ~2*(intercalates of f) or 4*(..); with
   the best f of order 10 (<= ~125-250) this is well below 1100.
3. **Cocyclic quasigroups** L[(a,i)][(b,j)] = (a+b+phi(i,j), f(i,j)) over kernel Z_2^2 x Z_5 or
   Z_2 x Z_10 with arbitrary phi (not necessarily a cocycle => non-associative). Per row pair
   the 2-cycle count becomes 2*(#fixed pts k of g with c(k)!=0) + 2*(#2-cycles of g with
   c(k)=c(k')). Potentially up to 10 per row pair, but the needed "all row quotients fpf
   involutions" is impossible for order 10, so this family tops out around 1100-1200.
4. **Dihedral-like non-groups**: keep the D_20 skeleton and repair it by local moves. Best bet.
5. **Simulated annealing / hill climbing on Latin trades.** A valid move: pick two rows
   i,j and a union C of cycles of pi = sigma_j sigma_i^{-1}; swapping the entries of rows
   i and j on the columns of C preserves Latin-ness (each column keeps its symbol set and
   each row keeps its symbol multiset). Symmetric column version reachable by transposing
   (transposition preserves the objective). Objective delta is cheap: only the 37 row pairs
   touching i or j change, each O(n). Very fast (>=10^6 moves/s in C).
6. **3-row trades**: same idea with three rows sharing the symbol set on a column set,
   cyclically permuting their entries. Richer move set; harder to generate.
7. **ILP / SAT / exact search**: hopeless at order 20 (huge search space) except as a check.
8. **Design-theoretic**: build from a resolvable structure / 1-factorisation of K_20 aiming at
   many "pairings"; hard to make it Latin.
9. **Trade-based construction from a power of two**: start from Z_2^4 (order 16, 960) and try to
   extend to order 20 by a 4x4 border; the border rows destroy most intercalates.
10. **Iterated local search with restarts from many seeds** (D_20, Z_2^2xZ_5, Z_20, random Latin
    squares reached by random trades), keeping the global best on disk. Combined with 5/6.

## Choice

Pursue 5 (+3 as seeds, +6 later): hill climbing / simulated annealing over Latin trades with
O(n) incremental scoring, seeded by D_20 (1100) and other group tables, with occasional free
transposes and random restarts. Everything written to /work/solution.txt whenever improved.
