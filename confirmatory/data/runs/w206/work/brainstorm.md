# polypack: packing the heptomino P = {(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)} into 47x47

Area bound: 47*47 = 2209, 2209/7 = 315.57 -> at most 315 copies. Target 315, fallback 314/313.

## Approaches
1. **Rectangle tiling + block composition.** Find rectangles R (w x h, 7 | w*h) that P tiles
   exactly; then write 47 = sum of such widths/heights and tile the board in blocks. Edge
   strips handled by extra search. Fast, gives a good lower bound quickly.
2. **Periodic lattice tiling.** Search for a periodic tiling of the plane with a small
   fundamental domain (e.g. 7x7, 14x7) and clip to the 47x47 window; repair the boundary
   cells with a small exact-cover search.
3. **DLX / exact cover with max-coverage branch and bound.** Build the full 2209-cell
   exact cover instance (all 8 orientations x all placements), run Algorithm X choosing the
   most-constrained cell, with iterative deepening on the number of pieces. Exact but slow;
   useful on subregions.
4. **Greedy randomized packing + ruin & recreate (LNS).** Fill greedily in random order;
   then repeatedly delete pieces in a random small window and re-solve that window exactly.
   Simple, robust, easy in C, scales to millions of iterations.
5. **Simulated annealing on placement list.** State = list of disjoint placements + list of
   "holes"; moves = move a piece to another legal spot / swap; cost = empty cells.
   Equivalent to 4 but with slower moves.
6. **Scanline/profile DP.** Process cells in row-major order, state = frontier occupancy.
   Piece spans <=4 rows so frontier needs ~2-3 rows of 47 bits = hopeless in general, but
   works if we restrict to structured (block) patterns or a narrower board.
7. **ILP / SAT formulation** solved by hand-written DPLL or by a custom CP with
   conflict-driven learning. No external solver available (no network); writing a decent
   SAT solver is possible but heavy.
8. **Column-generation style: tile with a small set of "gadgets".** Fix a palette of
   macro-blocks (rectangles tileable by P) and cover the board with macro-blocks by exact
   cover; leftover cells get single-piece placements. Very fast, near-block-tiling quality.
9. **Ejection chains / "hole filling":** keep a set of empty cells; for each empty cell try
   to insert a piece by shifting 1-3 existing pieces out of the way (BFS over shifts).
   Classic for polyomino packing; good at squeezing the last few pieces in.
10. **Hybrid: block tiling for the bulk + LNS(4)/ejection(9) on the boundary band.** Best
    of both: instant high baseline (313+) then local improvement to 315.

## Chosen plan
Start with (1)/(8) to get a structured baseline, then (4)+(9) hybrid in C for the last
pieces. Keep solution.txt updated with the best valid packing at all times.
