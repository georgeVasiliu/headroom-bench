# intercal: Latin square order 20, maximise intercalates

## Facts
- Intercalates between rows r<s = number of 2-cycles of tau_rs (permutation mapping the
  column holding symbol x in row r to the column holding x in row s). Hence
  I = sum_{r<s} c(tau_rs) <= 190*10 = 1900.  Equality iff every row pair differs by a
  fixed-point-free involution, which forces an elementary abelian 2-group acting
  semiregularly, so 2^k | 20 -> impossible for n=20. So 1900 unreachable.
- Group tables (Cayley tables of quasigroups) of order 20: I = (#non-identity
  involutions)*(n/2)^2.  Dihedral D_20 has 11 involutions -> 10*100 = 1000.
  Z_20, Z_2xZ_10, Z_2^2xZ_5 give 100, 300, 300.
- "Good" edge = row pair with 10 intercalates.  A set of rows pairwise good generates an
  elementary abelian 2-group acting semiregularly => clique number of the good graph <= 4
  => by Turan <= 150 good edges (1500) + remaining edges <= 9 each => crude bound 1860.

## Ten approaches
1. **Cayley tables of order-20 groups** (Z_20, Z_2xZ_10, Z_2^2xZ_5, D_20, Frobenius
   Z_5:Z_4, Z_4:Z_5...).  Cheap, gives 1000 (dihedral).  Isotopy-invariant.
2. **Direct/semidirect products of smaller squares**: intercalates of a direct product =
   product of intercalate counts, so bad (order4 x order5 = 0).
3. **Simulated annealing on Latin squares** with moves "swap the entries of two rows on a
   chosen set of columns" (always preserves the Latin property), incremental delta on the
   38 affected row pairs.  Start from D_20 (1000) and perturbed/random squares.
4. **Iterated local search**: hill-climb to local optimum, kick with a few random
   multi-column swaps, re-climb, keep if improved.
5. **Structure-guided search**: fix the good graph target (e.g. complete 4-partite on 20
   vertices, 150 edges) and try to realise it by choosing row permutations, then repair
   the column condition by local search.
6. **Quasigroup (not group) construction**: choose 20 permutations sigma_r of 20 points
   directly, maximise sum c(sigma_r sigma_s^-1), then repair columns (column condition =
   for each column, r -> sigma_r(c) bijective) by local search.
7. **Blow-up constructions**: 4x4 array of 5x5 Latin squares / 5x5 array of 4x4 blocks with
   non-direct-product internal fillings; intercalates can sit inside blocks or across them.
8. **Genetic / population method**: keep a pool of good squares, cross them by taking whole
   rows from one parent (row replacement then repair columns via a random matching).
9. **Tabu search** over the single-column-swap neighbourhood with an aspiration criterion,
   tabu list on (row pair, column) recently touched.
10. **Exact/large-neighbourhood reasoning**: because score = sum over row pairs of
    2-cycles, do a *pairwise-optimal* pass: for each pair of rows, optimally permute the
    two rows jointly (a 2-row local optimisation), then re-optimise columns likewise.

## Choice
Approach 3+4 (SA/ILS in C with incremental evaluation, several structured starts),
with 1 as guaranteed baseline.  If time permits, try 6 (column-repair after optimising the
row-difference objective) which directly targets the true objective.
