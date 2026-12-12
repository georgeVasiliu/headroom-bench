# Brainstorm: packing the heptomino P into 47x47

P = {(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)} (7 cells, 8 orientations allowed).
Board 47x47 = 2209 cells, so the trivial upper bound is floor(2209/7) = 315.

Approaches considered:

1. **Exact-cover tiling of small rectangles.** DFS with the "first empty cell" rule over
   a W x H rectangle. Tested all rectangles with area % 7 == 0 up to 14x14: none tile.
   Rectangles are hopeless, so a naive "tile blocks, patch the border" scheme fails.

2. **Torus (cylindrical) tilings.** Same exact cover but with wrap-around. A 14x7 torus
   *does* tile (14 pieces, 98 cells). A 7x7, 7x4, 7x3, 7x5, 7x6 torus does not. This
   reveals a genuine plane-periodic tiling with periods (14,0) and (0,7).

3. **Unfold the periodic tiling into the board.** Take the 14x7 torus tiling, unfold it
   to a plane tiling (wrapped pieces simply become ordinary translates - the union over
   all lattice translates still covers every cell exactly once), then keep all copies
   fully inside 47x47. Best phase over all 98 phase shifts x mirror: 283-284 pieces
   immediately, with holes only in a thin band along the two far borders.

4. **Greedy "most constrained cell first" fill.** Repeatedly place a piece at the free
   cell with the fewest feasible placements. ~265 pieces on its own; used as a
   multi-restart initialiser and as a repair operator inside larger neighbourhoods.

5. **Monotone LNS (ruin & recreate).** Pick a window, delete every piece touching it,
   and re-solve the resulting region exactly (DFS, min-options cell ordering, bound
   cur + free/7 <= best) with a node limit. Region = window + all cells of the deleted
   pieces (so the previous configuration is always feasible => no erosion). Accept if
   the region count does not decrease. This was the first version that worked (285).

6. **Hole-targeted windows + annealing acceptance.** Choose the window around a random
   uncovered cell; accept equal-count rearrangements (drift) and very occasionally a
   -1 move, always keeping the best snapshot separately. 285 -> 296 on top of the
   periodic-tiling initialiser.

7. **Stagnation kicks.** If no improvement for 25k iterations, restore the best
   solution, then delete a random 4x4..5x5 block and re-solve it with a huge node
   budget (1.5M nodes). Diversifies without losing the incumbent.

8. **Larger neighbourhoods via 128-bit masks.** Regions up to 128 cells are packed in a
   single unsigned __int128 bitmask, giving fast popcount/ctz pruning. Larger regions
   would need multi-word masks; not needed once (5)-(7) were tuned.

9. **Row/column transfer-matrix DP.** Rejected: the frontier would be ~3 columns x 47
   rows = 141 bits of state, far too large.

10. **ILP / branch-and-bound for optimality.** No solver is available offline, and
    proving 315 (or any tight bound) unreachable seemed hopeless in the CPU budget;
    used instead as a sanity check that 315 remains the only known upper bound.

Chosen path: (2)+(3) to build a strong initial packing (~290) and then (5)+(6)+(7) LNS
to polish it. Final verified score: 298 pieces (2086 cells; the remaining 123 cells are
scattered in the border band).
