# Brainstorm: pack max copies of the heptomino into 47x47

Piece P (7 cells): (0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1). Area 2209, upper bound
floor(2209/7) = 315 copies (4 cells left empty). Goal: reach 315 (or as close as possible).

1. **Direct DLX / Algorithm-X exact cover on the whole 47x47 board** with "first empty cell"
   branching and allowing up to 4 skipped (hole) cells. Depth 315, ~13k candidate rows.
   Simple, but search may blow up.

2. **Rectangle-block tiling + small leftover.** Find small rectangles exactly tiled by the
   piece (e.g. 4x7, 5x7, 7x7), tile a big sub-rectangle of the board periodically with them,
   then solve an exact-cover-with-holes problem on the thin L-shaped / strip leftover.
   Leftover 235..445 cells -> very tractable DFS. Leaves exact control of the hole count.

3. **ILP / set packing via scipy.optimize.milp (HiGHS)**: 2209 constraints, ~13k binaries.
   Might find 315 fast, might be slow; use as a cross-check / fallback.

4. **Greedy + local search (simulated annealing)**: maintain placement set, moves = remove k
   random pieces + greedily reinsert; maximize covered cells. Good for the leftover region
   and for repairing a periodic pattern.

5. **Exact-cover on "board minus 4 cells"**: enumerate hole candidates smartly (e.g. all
   4-subsets of a small corner/strip region rather than all C(2209,4)).

6. **Transfer-matrix / profile DP** on a 47-wide board (width 47 too large for 2^47, but do
   it on a narrow strip of width 4..7 to get strip-tiling certificates and counts).

7. **Periodic (lattice) construction**: search for a translational tiling of the plane by the
   piece with a lattice whose fundamental domain has area 7k; then clip to the board and fix
   boundary by local search.

8. **Multi-stage exact cover**: solve the board in horizontal bands of height 4..7
   (each band solved by DLX with a small interface), i.e. dynamic programming over bands
   with the "profile" of pieces crossing the band boundary.

9. **Coloring / invariant upper-bound analysis** to know whether 315 is even possible; if a
   4-cell hole set is forced, restrict the search using that structure.

10. **Randomized restarts of approach 2 with different block layouts** (which block type,
    where the seams are, mirrored patterns) until the leftover DFS reaches the bound.

## Chosen plan
Approach 2 (block tiling + exact cover on the thin leftover), with approach 4 (local
search / SA) as repair, and approach 1/3 as cross-checks. Rationale: the leftover region is
small (a few hundred cells), so a DFS with hole budget 4 is cheap and *proves* the count;
reaching 315 = 264 pieces in a 42x44 tiled rectangle + 51 pieces in the L-leftover is
plausible. Even a 314 or 313 packing is a solid score, but 315 is the target.
