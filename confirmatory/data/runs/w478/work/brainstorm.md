# Brainstorm (10 approaches)

Area bound: floor(2209/7) = 315 pieces (4 cells left over).

1. **Rectangle tilings.** Find a small rectangle that the heptomino tiles, then tile the
   board with copies of it. Tested exhaustively (C DFS, first-empty-cell): 7x4, 7x7, 7x14,
   7x21, 14x21, 21x21, 28x7, 47x7 ALL exhaust with "no tiling" (47x7 needed 59M nodes).
   => No rectangle tiles; this route is dead, but it proves the structure must be global.

2. **Periodic plane tiling via torus search.** DFS for tilings of p x q tori. Found:
   7x14, 14x7, 14x14, 7x28, 7x42 tile; 7x7, 7x21, 7x35 do not. So the plane has period
   (7,14) / (14,7). Used as a source of structure, but a period-7 window cannot be cut
   from a 47-wide board without boundary damage.

3. **Coloring / LP invariants.** Every copy covers 4 cells of one checkerboard colour and 3
   of the other. Board has 1105/1104 => p-q = 1 with p+q = 315 works, so no contradiction.
   Linear algebra over all periodic (p,q) colourings with constant piece weight gave only
   the trivial 1-dimensional solution => no periodic obstruction. No usable upper bound < 315.

4. **Profile DP over a 4x4 frontier.** Memoised (position, 16-bit frontier) DP. WRONG:
   a piece placed in row y-1 can reach columns far to the right, so the true frontier is
   4 rows x 47 columns. Early "no 315" and "max=361" results from it were discarded.

5. **Exact DLX / first-empty-cell backtracking.** Tried; gets stuck at depth 21 on 47x47
   because no horizontal band of rows can be completed (consistent with 1).

6. **Randomised greedy + restarts.** Fill cells in scan order, random valid placement at the
   first empty cell, leave a hole when nothing fits. 746k restarts in 25 s -> 267. Cheap,
   reliable baseline; saved as solution.txt.

7. **Ruin & recreate (LNS) with greedy refill.** Remove pieces in a window, refill greedily.
   Plateau only (267); refill was too weak.

8. **LNS with exact branch-and-bound refill (chosen).** Remove every piece touching a random
   window, then solve the freed blob exactly-ish: DFS over the freed bounding box, random
   placement order, bound placed + remaining/7 <= best. Accept on improvement. 267 -> 276
   in ~9 s of search. This was the best approach.

9. **Strip decomposition** (42x42 + 42x5 + 47x5) using the period pattern: rejected because
   the component rectangles provably do not tile.

10. **SAT/ILP encoding**: no solver available offline and the instance is far too large;
    a hand-written DPLL would not beat 8 within budget.

Result: solution.txt = 276 pieces (verified SCORE 276).
