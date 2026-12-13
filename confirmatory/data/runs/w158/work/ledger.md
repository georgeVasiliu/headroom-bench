# Ledger

Beliefs about this problem (n=20, maximise intercalates).

1. **Row-pair bound.** I = sum over row pairs of #2-cycles of the relative permutation, each <= n/2 = 10, so I <= 1900.
   Status: supported (proof). Also k_ij = 9 impossible (20-2k must be 0 or >=3).

2. **Group tables give I = (#involutions) x (n/2) x (n/2).** Max over groups of order 20 is the dihedral
   group D20 (11 involutions) -> 1100. Abelian Z2xZ10 -> 300, cyclic Z20 -> 100, Z5xZ2^2 -> 300.
   Status: supported (verified by code: 1100).

3. **Direct product formula.** I(L1 x L2) = n1^2 I2 + n2^2 I1 + 4 I1 I2. Consequences: doubling any order-10
   square gives 100 + 8 I(10); SA found I(10) = 125 (= D10, Turan-optimal 25 full pairs), so doubling caps at 1100.
   Status: supported. Killed the "build order 20 from order 10/5 blocks" plan.

4. **Cliques of mutually full row pairs have size <= 4** (2^(k-1) must divide n; for n=20, <= 4), so full-pair
   graph is K5-free: Turan allows up to 150 full pairs (1500) vs 110 achieved by D20. Cross-group-full (Turan-style)
   structures are blocked: fixing one row makes all its full neighbours pairwise-transposition-disjoint FPF
   involutions, and 4 commuting such involutions force a Z2^2 acting on 5 orbits of size 4, leaving no room for
   a further commuting involution.
   Status: open/partially killed (no construction found above 110 full pairs).

5. **Local search cannot beat the dihedral value with Latin-preserving moves** (row/column cycle switches, unions of
   cycles, intercalate switches). Tested: 60M+ moves from D20 -> stuck at 1100; order 10 -> 125; order 12 -> 252
   (= D12) although Turan allows 48 full pairs there. The 2x2 "transpose" move is NOT Latin-preserving (verified
   counterexample), only cycle switches are.
   Status: supported.

Conclusion: solution.txt = dihedral table of order 20, score 1100 (11x the given weak solution).
