# Brainstorm: max intercalates in Latin square of order 20

Goal: maximize # of 2x2 Latin subsquares (intercalates). Score = count.

Key facts/observations:
1. Intercalate count is invariant under isotopy (row/col/symbol permutations) and transpose.
2. Per row-pair bound: for rows r,s, columns are partitioned into 10 symbol-pairs; each
   column-pair that is an intercalate uses a distinct symbol pair => t(r,s) <= 10.
   Hence I <= C(20,2)*10 = 1900. Same bound per column pair / per symbol pair.
3. Equality I=1900 would need every row pair to have sigma = rho_s^-1 rho_r a fixed-point-free
   involution, and all pairwise products fpf involutions => elementary abelian 2-group acting
   semi-regularly on 20 columns => group order divides 20 and is a power of 2 => order <= 4,
   but 19 distinct involutions needed. So 1900 impossible. (Max clique of "perfect" rows = 4.)
4. Substitution ("blow-up") construction: rows = k blocks of m (m = 2^a fiber size),
   L[(i,g)][(j,x)] = (h(i,j), g+x+c(i,j)) with c(i,j)=p(i)+q(j).
   - within-block pairs: k^2 * I(F), F = Z_2^a table (I(F)=m^2(m-1)/4)
   - cross-block: m^3 * I(h) (each h-intercalate gives m^3 intercalates)
   For n=20: m=4, k=5, F=Z_2^2 (I=12): I = 25*12 + 64*I(h) = 300 + 64*M(5).
   For m=2,k=10: 100 + 8*M(10), and M(10)=25+8*M(5) => same 300+64*M(5). Consistent.
   For n=2^k this recursion gives exactly n^2(n-1)/4 (the bound) -> validates the formula.
   => If M(5)=20 (max possible for order 5) we get 1580.
5. Dual view: for each symbol pair {a,b}, the 0/1 matrix of a/b positions is 2-regular
   bipartite; #intercalates on {a,b} = #4-cycle components <= 10.

10 approaches:
A. Compute M(5) exactly (enumerate 56 reduced order-5 squares); build 5x4 substitution
   with fiber Z_2^2 -> 300+64*M(5). (Most promising, cheap, structured.)
B. Same but fiber Z_4 (cyclic) or non-group order-4 squares; check cross counts.
C. 4x5 substitution (fiber order 5, quotient order 4 = Z_2^2): 16*M(5)+300.
D. 2x10 / 10x2 substitutions (fiber Z_2 / order-10): 100+8*M(10).
E. Local search (simulated annealing) on Latin squares of order 20 with 2-row cycle
   switches, seeded by the best structured square; delta-evaluate intercalate count.
F. Exhaustive-ish search over the block-structured family (vary c(i,j), h) to squeeze more.
G. Two different Z_2^2 orbit partitions (A-blocks vs B-blocks, K_{5,5} minus matching
   model) - rows from two overlapping 4-cliques; check cross t values.
H. Cayley tables of groups of order 20 (D_10 has 11 involutions -> 110; Frob -> 50; etc.)
   - weaker but gives a baseline family.
I. Random Latin square generation + hill climbing on intercalates (pure stochastic).
J. Generalize: rows = 5 blocks of 4 where the fiber Latin squares f_ij vary per cell;
   optimize over f_ij and c_ij with hill climbing inside the family.

Chosen: A first (compute M(5), build construction, verify), then E/F/G to try to beat it.
