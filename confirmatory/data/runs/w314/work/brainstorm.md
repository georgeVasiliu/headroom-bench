# Brainstorm: maximise intercalates in a Latin square of order 20

## Structure / theory gathered first
- Rows as permutations p_r (column->symbol). Intercalates between rows r<s = number of
  2-cycles of sigma = p_s^{-1} p_r (always fixed-point-free). Max per row pair = n/2 = 10,
  attained iff sigma is an involution. Trivial upper bound C(20,2)*10 = 1900.
- 1900 needs all pairs to be involutions => rows form an elementary abelian 2-group => n a power of 2.
  So 1900 unreachable for n=20.
- If a clique of rows pairwise has involution quotients exists, the involutions commute, and
  pairwise products must be fixed-point-free => orbits of size 4, so clique size <= 4 (since 8 does not divide 20).
- Group tables: intercalates = (#involutions) * (n/2)^2. Z20: 1 -> 100. D10: 11 -> 1100.
- Product Z2 (x) L(10): I = 8*I(L) + 100. General: I(G (x) L) = m^2 I(L)(1+inv(G)) + inv(G) m^2 k^2/4.
- General 2x2 block construction: rows/cols/symbols split in 2 groups of 10, blocks A00,A11 on
  symbol group 0, A01,A10 on group 1, any Latin squares of order 10. Then
  I = sum I(Aij) + Y(A00,A11,A01,A10) where Y counts quadruples with the two cross conditions.

## Approaches
1. Dihedral D10 Cayley table = 1100 (baseline, computed above). Cheap, do first.
2. Z2-lift of a good order-10 square: I = 8 I(L10) + 100. Requires max-I(10) search.
   Search order 10 exhaustively-ish with SA (small, fast), then lift.
3. Direct simulated annealing on order 20 using "cycle flip" moves:
   pick two rows and a cycle of p_s^{-1}p_r, swap the two rows' entries on that cycle (valid,
   self-inverse move). Same for column pairs and symbol pairs. Full recount is only 190*20 ops.
4. Greedy hill climbing with random restarts over the same move set (accept only improvements),
   plus plateau moves.
5. Generalised block constructions (2x2 blocks of order 10, or 4x4 blocks of order 5) optimised
   block-by-block (small subproblems, then lift).
6. Z2^2-lift of order-5 squares: 300 + 64 I(L5). Needs I(5) search (I(5) <= 10).
7. Iterated lift chain 5 -> 10 -> 20 with SA at each level (smaller spaces, faster evaluation).
8. Random restarts from randomised Latin squares (cyclic + random cycle flips), pure SA.
9. Threshold accepting / tabu search variant with incremental delta evaluation.
10. Take best square found, then post-process with exact local search over all single moves
    (best-improvement) until local optimum, several times from perturbations.

## Chosen plan
Start with (1) to validate the counter, then run (3)+(4) SA/hill-climbing in C on order 20
seeded with D10, and separately (2) SA on order 10 followed by the Z2 lift. Keep the best.
