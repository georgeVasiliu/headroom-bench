# Approaches considered for polypack (47x47, one heptomino)

1. **Exact cover (DLX) for a full 315-piece tiling.** Bound 2209/7 = 315.57, so 315 would need exactly 4 holes (holes ≡ 4 mod 7). Tried first-empty-cell DFS with a 4-hole budget; too large / infeasible.
2. **Rectangle tiling search.** Enumerated all m x n with 7 | mn, m,n ≤ 28: *no rectangle tiles* (7xN, 14xN all fail; verified by two independent solvers). So no block decomposition exists.
3. **Torus / periodic tilings.** Complete search on p x q tori (all 7 cells distinct mod p,q). Only 4x4 (2 pieces), 4x8 (4), 7x8 (7), 8x8 (8) work: density exactly 7/8. 8x12/12x12 no full tiling.
4. **Max-packing on small boards (complete DFS with piece-count bound).** 4x4→2, 8x8→8, 8x16→16, 10x10→12 (all = 7/8 density); 7x7→5 (5/7). Suggests 7/8 as the practical density ceiling.
5. **LP relaxation (HiGHS).** Primal packing LP and its dual over all 15840 placements give exactly 2209/7 = 315.57 for every period tried → useless; integrality gap is total.
6. **Coloring/invariant upper bounds.** 4-coloring by (x mod 2, y mod 2): every piece covers a {3,3,1,0} multiset. Mod-4 linear weightings were explored, but every candidate marking can be shifted to hit 0 marked cells, so no valid bound was found (the "282" bound from (x+2y) mod 4 was refuted by checking all placements).
7. **Simulated-annealing / ruin-and-recreate LNS from random greedy start.** Gave 227–232 only.
8. **CHOSEN: periodic 7/8 pattern (4x4 block with 2 pieces, repeated 11x11 = 242 pieces) then large-neighborhood search.** Each move removes every piece intersecting a random s x s window (s = 6..12, biased toward empty cells), then a DFS with a node budget re-optimizes the window (cells may be left empty). Monotone: 242 → 265 → 266.
9. **Strip decomposition** (11 strips of 4x47 + one 3x47): each 3/4-wide strip caps at ~7/8 density, giving ≤ ~271; dominated by approach 8.
10. **MILP with HiGHS on 15840 binaries** — plausible but too expensive for the CPU budget; approach 8 was preferred.

Result: 266 verified copies (solution.txt), up from the 1-piece seed.
