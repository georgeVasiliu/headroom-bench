# Brainstorm: packing heptomino P into 47x47 (area 2209, area bound = 315 pieces)

P = {(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)}; 8 orientations allowed.

Approaches considered:

1. **Area bound + block decomposition.** 315*7 = 2205, so at most 315 pieces (4 holes).
   Decompose 47x47 into rectangles that are exactly tileable by P (e.g. 7x7, 7x5, 5x7,
   7x42 strips), plus a small leftover corner (5x5) where we pack 3 pieces by hand.
   47 = 6*7+5.  If 7x7 and 5x7 are tileable and 5x5 fits 3 pieces -> score 315 = optimal.

2. **Rectangle-tiling search (transfer/DFS)** to find which a x b rectangles P tiles
   (a*b multiple of 7), then a block-cover DP over the board maximizing covered area.

3. **General exact-cover DFS** over the board with "first empty cell" ordering, with a
   small budget of allowed holes (<=4), restarts + randomized ordering.

4. **SAT/ILP-style**: encode as exact cover and run DLX with most-constrained-column
   heuristic; for holes use slack variables.

5. **Simulated annealing / local search** on a placement list (move/rotate/delete pieces),
   maximize count. Good fallback if structured tiling fails.

6. **Stripe DP with profile of width w** on transposed board, using w up to ~12 and
   combining strips of width 12 (47 = 4*12 - 1) -- too complex; only as a check.

7. **Greedy + repair**: place pieces in row-major order greedily, then repair holes by
   local rearrangements in a window.

8. **Precomputed periodic pattern**: find a translation-periodic tiling of the infinite
   plane with P (period vector search), then cut out the 47x47 window and fix the border
   with local search.

9. **Exhaustive search on small boards (n<=12)** to gather data on the optimal hole count
   per board size and infer a constructive pattern.

10. **Boundary-layer construction**: tile interior with big blocks, then tile each of the
    four border strips with a specialized 1-D pattern (repeating unit of length 7 along a
    strip of width 5).

Chosen: (1)+(2): find exactly-tileable rectangles with DFS, then assemble the board from
them; handle the small leftover with a separate small search. This targets the optimal 315.
