# Brainstorm: packing a fixed heptomino into 47x47

Piece P = {(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)}; 8 orientations; bounding boxes 3x4 or 4x3.
Board 47x47 = 2209 cells; 2209 = 7*315 + 4, so the theoretical max is 315 copies (4 cells unused).

Approaches considered:

1. **Exact DLX / Algorithm X with branch-and-bound on max packing.** ~17k placements,
   exact-cover maximisation is NP-hard; full-board B&B will not finish, but useful on
   small windows (see 6).
2. **Profile DP over columns/rows.** Pieces span 4 rows and 3-4 columns, so the frontier
   is ~141 bits -> state space far too large. Rejected as an exact method, but the idea
   of "transfer matrix on a periodic pattern" (3) is fine.
3. **Periodic tiling construction.** Find a small rectangle R (area multiple of 7) that the
   piece tiles exactly; tile the 47x47 board with translated copies of R and patch the
   remainder with a local search. Gives a guaranteed 100% dense interior.
4. **Randomised greedy + repair (min-conflicts on the conflict graph).** Fast, gives good
   but usually not optimal packings.
5. **Large-neighbourhood search (LNS).** Maintain a valid packing; repeatedly pick a small
   window, delete every piece touching it, and re-optimise that window exactly with DFS.
   Very effective for packing problems, easy to implement in C, anytime (keeps best).
6. **Exact DFS with MRV over a window + bitboards (64-bit masks per row).** Inner engine
   used by 5.
7. **Simulated annealing on a fixed set of placements with overlap penalty.** Works but
   slower to converge than LNS for this density.
8. **Dancing-links (Knuth DLX) with iterative deepening on number of uncovered cells.**
   Good for verifying whether a rectangle is perfectly tileable (used inside 3).
9. **Integer programming via branch-and-bound on LP relaxation** (no solver available);
   writing an LP solver by hand is too costly. Rejected.
10. **Grow a packing cell-by-cell in scan order with backtracking limited to a band**
    (e.g. "first empty cell, try all placements covering it, recurse") with a piece-count
    bound; combined with restarts this is essentially 5/6 with a global order.

Chosen plan: (3) then (5)+(6). First use (1)/(8) to find exactly tileable rectangles, then
run a C large-neighbourhood search over the full board starting from a dense construction,
keeping the best solution on disk. Verify each saved solution with verify.py.
