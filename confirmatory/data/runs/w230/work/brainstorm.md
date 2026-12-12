# Brainstorm: pack 315 copies of a heptomino into 47x47

Area bound: 2209 = 7*315 + 4, so 315 copies max (4 cells left empty).

1. **Exact cover / DLX with 4 "discardable" cells.** Columns = 2209 board cells, rows =
   every legal placement (~16k). Standard DLX min-column heuristic; additionally a column
   may be "covered" as a hole at most 4 times (leaving a cell empty). Area forces exactly
   315 rows. Most promising: complete search, finds 315 if it exists.

2. **Checkerboard / modular colouring bound.** Each copy has 4/3 or 3/4 split of the two
   checkerboard classes; board has 1105/1104. Gives only 7k<=2209 -> k<=315. Try mod-2 x mod-2 y
   classes (4 classes, 576/552/552/529) as an ILP for a tighter bound / infeasibility proof.

3. **Periodic tiling of the plane.** Find a lattice translation tiling by the piece, then
   fill a large square region with the periodic pattern and patch the boundary by search.

4. **Rectangle block tiling.** Find exact tilings of small rectangles (7x4, 7x8, 7x7, 14x14...)
   and combine blocks to cover 47x47 minus a small residue, patched by DLX.

5. **Row-by-row profile / transfer-matrix DP.** Sweep the board column by column keeping a
   frontier profile; count fillings. Good for existence checks on strips, used as a
   subroutine for the boundary.

6. **Greedy + simulated annealing / min-conflicts.** Maintain a packing, move = remove k
   pieces in a window and refill greedily; penalise uncovered cells. Fast, non-exhaustive,
   good fallback if DLX explodes.

7. **ILP / LP with CP-SAT style propagation.** No solvers available, so emulate: bound each
   cell's possible covers, run constraint propagation (singleton columns, Hall-type
   arguments) to prune.

8. **Randomised restart DLX.** Same as 1 but shuffling row/column order per run, plus node
   limits, to explore diverse subtrees; keeps best found.

9. **Constructive symmetry approach.** Try to build the packing from repeated 2x(7-ish)
   motifs found by local search over small windows (e.g. tile 7x4 blocks then fix seams).

10. **Lexicographic top-left search with holes.** Force the top-left uncovered cell to be
    either covered or a hole (hole budget 4), i.e. the DLX of (1) but with a fixed cell
    order; cheapest to implement, weaker heuristic.

Chosen: approach 1/8 (DLX with 4 hole-budget, randomised restarts), with 4/6 as fallbacks.
