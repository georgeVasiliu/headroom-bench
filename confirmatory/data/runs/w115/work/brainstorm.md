# polypack 47x47 with one heptomino — approaches

Piece P (3x4 bounding box):
```
X.X
XXX
X..
X..
```
Area 2209 = 7*315 + 4, so the theoretical maximum is 315 pieces (4 cells wasted).
Goal: reach 315 (or as close as possible).

Approaches considered:

1. **Exact rectangle tiling + remainder.** Check whether P tiles any m x n rectangle;
   if so tile 47x47 with it and patch the fringe. -> TESTED: exhaustive search up to
   19x19 finds NO rectangle tiling at all. The piece is not a rectangle-tiler, so this
   route is dead (any near-perfect packing must be genuinely non-rectangular).

2. **Torus / periodic tiling.** Find a periodic tiling of the plane (period (p,q) torus),
   lay it on the board. Density near 1 but boundary waste is O(perimeter) ~ tens of
   pieces lost. Useful only as an upper-bound / pattern source, not for 315.

3. **Direct DFS exact-cover (first-free-cell scan order) with a hole budget.**
   Recursively: take the first uncovered cell in row-major order; try every placement
   anchored there (a placement containing that cell with smaller index is impossible
   because smaller cells are already filled); if none works, mark the cell as a hole
   (at most H = 2209 - 7T holes). Target T = 315 first. Prune with
   `pieces + free/7 < T`. Cheap and exact. This is the main plan.

4. **DLX with most-constrained-cell (MRV) heuristic.** Stronger pruning but O(cells x
   placements) per node in Python; doable in C only for a restricted frontier.

5. **Row-by-row profile DP.** Profile width 47 is far too big for exact DP, but a
   windowed "transfer" heuristic could produce good fillings; loses at boundaries.

6. **Local search / simulated annealing.** Start from a dense greedy packing, then
   move/rotate/delete pieces to reduce wasted cells. Good as a fallback if DFS times out
   at 314-315.

7. **Solve small boards exhaustively** (7x7, 8x7, 14x14, 21x21 ...) to learn the true max
   density and the shape of holes; then embed the patterns in 47x47.
   If e.g. 47x47 minus a few cells decomposes into a few tileable rectangles-with-holes,
   we can stitch blocks.

8. **Block stitching.** Find a tileable region of size 7k for a small patch (e.g. a
   rectangle with one hole, or a "L/plus" shape), then tile 47x47 with translations of
   that patch leaving only a small remainder, finished by DFS (approach 3).

9. **Column-band decomposition.** Tile vertical bands of width 4 or 5 (bounding box is
   3x4 / 4x3) independently; each band is a 1-D sequence problem; waste only along band
   borders. Gives quick dense packings (~300+) as a safety net.

10. **Randomized restarts of approach 3** with different placement orderings and hole
    positions (plus symmetry breaking on the 4 holes), keeping the best solution found
    and writing it to disk after every improvement.

Decision: implement 3 (C, fast) with randomized restarts (10) and, if the 315 target is
infeasible in the budget, fall back to target 314, 313 ... and to 6/9 for a safety net.
