# polypack: pack heptomino copies into 47x47 (max copies)

Piece P = {(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)}.
Parity fact: every orientation has exactly 4 even cells (x+y even) and 3 odd cells
(rotations/reflections map parity to itself). Board 47x47 has 1105 even, 1104 odd cells.
So #pieces k satisfies 4k <= 1105 => k <= 276. Also 7k <= 2209 => k <= 315.
=> Upper bound = 276 (= floor(1105/4)). Target: achieve 276.

276 pieces use 1104 even + 828 odd cells, leaving 277 empty cells (276 odd + 1 even),
i.e. exactly one empty odd cell per piece: a "piece + one odd hole" module picture.

Approaches brainstormed:
1. Direct DFS exact-cover with holes allowed only on odd cells (branch on first
   uncovered cell; even cells must be covered, odd cells may be left as holes),
   with pruning by the parity bound. Randomised restarts.
2. Module composition: tile board by sub-rectangles that each admit "pieces + odd holes"
   tilings, e.g. 40x40 by 4x4 blocks (2 pieces + 2 odd holes each), right 7x40 strip and
   bottom 47x7 strip from 7x8 blocks (7 pieces + 7 odd holes) and a 7x7 corner
   (6 pieces + 1 even + 6 odd holes). 200+35+35+6 = 276.
3. Simulated annealing / local search on sets of placements maximising count.
4. Exact cover (DLX) treating holes as monomers with colour restriction; use bound.
5. Look for a lattice-periodic "piece+hole" 8-cell module tiling the plane, then clip.
6. ILP/LP duality to confirm 276 optimal, then construct via pattern.
7. Column-by-column transfer-matrix DP (profile DP) over rows with state = occupancy
   profile, maximising pieces; 47 columns -> state space 2^47 too big, but a window of
   ~4-5 columns with hashing may work.
8. Greedy + repair: greedy fill, then rip up conflicting pieces near holes and re-fill.
9. Randomised greedy many-restart (fast, gets near-optimal), then local improvement.
10. Hand-designed periodic pattern with period 4 (2 pieces per 4x4 block) with special
    border patterns for the 3-wide remainder (47 = 4*11+3).

Chosen: approach 2 (modular construction) as primary, validated by small DFS
solvers for each module (4x4, 7x8, 7x7). Falls back to approach 1 (global DFS with
odd-cell holes) if a module is impossible.
