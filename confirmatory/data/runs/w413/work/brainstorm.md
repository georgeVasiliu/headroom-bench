# polypack brainstorm

Piece: heptomino P = {(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)} (8 orientations).
Board 47x47 = 2209 cells, so at most floor(2209/7) = 315 copies (2205 cells, 4 holes).

Approaches considered:
1. Rectangle tiling + patchwork. Enumerate all rectangles with area % 7 == 0 and test
   tileability by a profile DP (rows r..r+3 state). RESULT: none tile for w<=16,h<=25.
   Also no torus (w,h<=10) tiles. So no rectangle/repeatable block exists -> abandoned.
2. Colour/parity invariant search (GF(2) linear algebra over all 15840 placements,
   find colourings whose piece-sum is translation/orientation invariant). Rank = 2209 of
   2210 unknowns -> only the trivial all-ones invariant, i.e. no mod-2 obstruction to 315.
3. Exact cover / DLX over the board allowing 4 skipped cells: DFS on the first empty cell
   (row-major) with a skip budget of 4. Ran 60 s without success; search space too large.
4. Greedy row-major fill with random restarts (randomized candidate choice). ~255-261
   copies; leaves ~420 uncovered cells.
5. Ruin-and-recreate local search: pick a hole, take a window around it, delete all pieces
   hitting the window, re-solve the window (bitmask DFS maximising covered cells), accept
   only improvements. This is the approach pursued; reached 260-264.
6. Composite block search: pair pieces (e.g. P + 180-rotated P = 4x4 square minus 2 cells)
   then tile the plane with the block. Block tilings reduce to rectangle tilings, which
   fail, so abandoned.
7. Row-band DFS / profile DP over 47-wide bands (3-row profile = 141 bits) - state space
   far too large for exact DP; a bounded DFS variant is essentially approach 3/5.
8. Simulated annealing on placements with piece add/remove/relocate moves - slow because
   the objective only changes by multiples of 7 inside self-contained regions.
9. Iterative deepening on the number of uncovered cells inside a window (exact-cover with
   skip budget b = 0,1,2,...). Prunes well but is infeasible to refute at b=0 in the node
   budget, so it wasted time; the maximising DFS of (5) was more productive.
10. Column-oriented or spiral filling order to reduce end-of-board holes - a variant of
    the greedy in (4); minor gains only.

Chosen: (4)+(5): randomized greedy restarts, then window ruin-and-recreate with a bitmask
maximising DFS, keeping the best packing found, saved to disk continuously.

Result stored in solution.txt: 260 valid copies (verified by verify.py).
