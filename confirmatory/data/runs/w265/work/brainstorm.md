# intercal: Latin square order 20, maximise intercalates

## Key structural facts (derived)
- For a row pair (r,s) define sigma_{rs} = pi_s o pi_r^{-1} (pi_r = row r as permutation col->symbol).
  #intercalates on that row pair = #2-cycles of sigma_{rs}. sigma is always a derangement.
- Upper bound: C(20,2)*10 = 1900. Equality needs every sigma an involution => the 20 rows would be a
  coset of an elementary abelian 2-group acting semiregularly on 20 points => order must divide 20 and be a
  power of 2 => impossible. So 1900 unreachable.
- Degree bound: if t~r and t~s (both quotients involutions) then pi_r,pi_s commute, generate an elementary
  abelian group acting semiregularly => |G|<=4 => neighbourhood of any vertex has size <=3. So at most 30
  involution pairs (<=300 intercalates from those).
- A non-involution derangement of 20 points has at most 8 two-cycles (16 pts in 2-cycles + one 4-cycle).
  => total <= 30*10 + 160*8 = 1580 (loose).
- order-5 Latin square: each row pair contributes <=1 (derangement of 5: type (5) or (3,2)) => I(psi)<=10.

## Approaches brainstormed
1. Group tables / isotopes (Z20, Z2xZ10, Z2^2xZ5): isotopy-invariant, gives 100/300/300 only. Weak.
2. Semidirect product L[(x,i)][(y,j)] = (x xor y xor alpha(i,j), psi(i,j)), x in Z2^2, i in Z5:
   same-i pairs give 10 each (300); cross pairs give 4*I_{i,i'}(psi). Score = 300 + 64*I(psi) <= 940.
   Requires order-5 psi with I=10.
3. Same with Z2 x Z10: score = 100 + 2*I(psi10); needs very good order-10 square.
4. Blow-up of order-4 Z2^2 square by order-5 blocks with cell-dependent shifts: ~300.
5. Direct product of order 4 and order 5 squares: I4*I5 small.
6. Simulated annealing over Latin squares with minimal-trade moves (intercalate switch + 6-cell hexagon
   trade switch), incremental score, starting from best construction. Main engine.
7. Search over richer parametric families (alpha depending on x,y too; h(x,y) in the Z5 coordinate).
8. Exhaustive over all 56 reduced order-5 squares to get max I(psi), then use construction 2.
9. Row-pair-targeted greedy repair (2-opt style: try all trades touching a bad row pair).
10. Random restarts + tabu search variant of 6.

## Chosen plan
Best construction (2)/(3)/(7) as seed, then long simulated annealing with trade moves.
