# Brainstorm: pack 7-cell heptomino copies into 47x47 (max 315)

Piece: X.X / XXX / X.. / X.. (7 cells). 8 orientations (rot+reflection). Board 2209 cells.
Upper bound floor(2209/7)=315 (4 cells left empty).

1. Exact cover (DLX / Algorithm X) over 2209 cell-columns with the option of leaving
   at most 4 cells uncovered ("hole" branch). Branch on the empty cell with fewest
   feasible placements; allow hole only while holes_used < 4. Save best found.
2. Rectangle decomposition: find which rectangles a x b the heptomino tiles (backtracking
   on small boards), then partition 47x47 = 42x47 (six 7-wide strips) + 5x47 needing
   33 pieces + 4 holes, or 42x42 + 5x42 + 47x5, etc. Combine tilable blocks.
3. Randomized greedy + local search / simulated annealing on the set of covered cells,
   repeatedly repacking a local window.
4. Profile / transfer-matrix DP on strips of width <= 7 (state = frontier bitmask),
   then glue strips; a 47-wide DP is too big but 7-wide strips work.
5. Periodic tiling of the plane by the piece (find a small fundamental domain), cut out
   47x47 and repair the boundary locally by local search.
6. SAT/CP encoding (one boolean per placement, exactly-one per cell, <=315 total) solved
   with a hand-written CDCL/DPLL solver.
7. ILP-style LP relaxation + rounding (no external solver available; risky).
8. Genetic / beam search over tilings.
9. Choose the 4 holes first (heuristically, e.g. in a corner block), then run pure exact
   cover on the remaining 2205 cells (a true exact-cover problem, DLX is fast).
10. "Hole monominoes": add 4 monomino columns/pieces and require exactly 4 used; solve
    with DLX and a cardinality constraint on the 4 monomino rows.

Plan: start with (2) to learn rectangle tilability, then (1)/(9) exact cover with holes,
falling back to (3) local search if the exact search stalls. Always keep solution.txt
updated with the best verified packing.
