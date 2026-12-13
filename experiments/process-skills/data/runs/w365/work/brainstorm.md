# Brainstorm: pack 315 heptominoes (7 cells) into 47x47 (2209 cells, 4 holes)

Upper bound: floor(2209/7) = 315 (leaves 4 cells empty).

Approaches considered:

1. **DLX / exact-cover backtracking with 4 holes.** Columns = 2209 cells; rows = all
   placements (~17k). Branch on the first uncovered cell in scan order, try every
   placement covering it, plus a "hole" branch with a global budget of 4 holes.
   Fast in C with bitboards; risk of exponential blowup but board is very regular.

2. **Randomized greedy + simulated annealing on placements.** Repeatedly place pieces
   greedily; local moves = remove k pieces, re-greedy in the freed region; keep best.
   Cheap, parallelizable via restarts, good for reaching 300+ quickly.

3. **Periodic tiling construction.** Find small rectangles (e.g. 7x4, 7x8, 7x7) that this
   heptomino tiles; then tile most of 47x47 by translated blocks and repair the leftover
   boundary strip with a small local search. Very robust if a good block exists.

4. **ILP / SAT encoding.** Encode placements as binary variables, exactly-one per cell
   (with <=4 slack), maximize count. No external solver available; would need own
   LP relaxation -> not practical, but a hand-rolled DFS with LP-free bounds (area bound)
   is basically approach 1.

5. **Cell-ownership local search.** Each cell labelled by a piece id; moves re-assign cells
   between pieces, penalising cells whose neighbourhood does not match the shape.

6. **Column generation / pattern tiling.** Tile by repeated "strip" patterns (e.g. a 47x7
   band tiled by a fixed periodic motif), leaving a thin remainder band handled exactly.

7. **Divide & conquer strips.** Tile 47x42 with a periodic block pattern (6 blocks of 7
   rows), then solve the remaining 47x5 band together with the last block by search.

8. **Beam search / genetic over placement sets.** Keep a beam of partial packings scored
   by covered cells + boundary regularity.

9. **Greedy with lookahead + repair by matching.** Place pieces to fill "concave" cells
   first; when stuck, remove a small cluster and re-solve exactly (DLX on the cluster).

10. **Perfect-packing relaxation.** Ignore board boundary: find a lattice tiling of the
    plane with period (a,b); then cut and shift rows/columns to fit 47x47, patching the
    seams locally (works if a tiling with small period in one direction exists).

Chosen plan: first explore (3)/(10) computationally (find tileable rectangles / periodic
patterns), then build a fast C exact-cover search (1) with MRV + hole budget, seeded and
restarted, and a randomized-greedy+repair local search (2) as a fallback to get high
scores quickly. Keep the best valid packing on disk at all times.
