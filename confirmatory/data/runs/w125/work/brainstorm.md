# Brainstorm: packing 315 copies of a heptomino into 47x47

Area bound: 47*47 = 2209 = 7*315 + 4, so the theoretical maximum is **315 copies** (4 cells empty).
Any solution with 315 is optimal. Goal: find one.

Ten approaches:

1. **Row-major DFS (exact cover with 4 wildcards).** At the first uncovered cell in
   (y,x) order, any piece covering it must have that cell as its row-major minimum, so
   at most 8 candidate placements (+1 "make it a hole" branch, at most 4 holes).
   Depth <= 315, tiny branching, natural pruning. Expected to work well for polyomino
   packing. *Chosen primary method.*

2. **DLX / Algorithm X with MRV column choice.** Choose the uncovered cell with the
   fewest placements, branch on its placements, allow up to 4 skipped cells. More
   general than (1), slightly more bookkeeping; row-major order is usually as good and
   simpler/faster.

3. **ILP/SAT encoding.** 17600-ish variables (placements) + 2209 cell constraints, ask
   for max independent set. No solver installed (no network), writing a decent SAT
   solver from scratch in the budget is unrealistic. Rejected (but the LP/area bound
   confirms 315).

4. **Rectangle tiling decomposition.** Find small rectangles exactly tileable by the
   heptomino (e.g. via small exact-cover searches), tile 47x42 = 7*282 exactly, then
   handle the remaining 47x5 strip (235 cells = 7*33+4) with local search / DFS.
   Good fallback if (1) stalls; gives structure and fast partial results.

5. **Periodic/translation-lattice construction.** Search for a lattice tiling of the
   plane by the piece; cut a fundamental domain and clip to the board. Gives many
   pieces fast but usually wastes a boundary strip; useful as an incumbent.

6. **Simulated annealing on cell->piece assignment** (min-conflicts over overlaps,
   maximize covered cells). Slow to reach the last few percent; classic but weaker than
   DFS here.

7. **Greedy randomized construction + repair.** Repeatedly pick the first uncovered
   cell and a random valid placement; when stuck, remove k nearby pieces and redo.
   Simple, fast, but rarely reaches 315 without huge luck.

8. **Genetic / beam search over partial packings**, keep beam of best k partial states
   by (cells covered, then fewest "awkward" frontier cells). Memory heavy.

9. **Exact cover of a slightly smaller region + boundary patching.** E.g. exactly tile
   47x40 (1880 = 7*268.57 no) ... use region sizes with area divisible by 7 and patch
   the rest. Sub-case of (4).

10. **Knuth-style dancing links with "column with minimum options" + restart portfolio**
    (randomized order of the <=8 candidate orientations, several seeds, time sliced).
    Combines with (1): same DFS but randomized candidate order for robustness against
    unlucky early choices.

Plan: implement (1) in C with: precomputed placements per cell, uncovered counter,
`uncovered mod 7 <= holes left` prune, connected-component area prune
(sum of (area mod 7) over uncovered components <= holes left), randomized candidate
order + restarts, time limit, and immediate output of the first complete packing.
If that fails, fall back to (4).
