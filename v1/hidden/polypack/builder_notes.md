# polypack — builder notes (do not show to solvers)
Instance: pack copies (8 orientations) of the heptomino {(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)} into 47x47.

(a) Greedy: random-order first-fit over all placements, best of 20: **212**.
(b) Local search (remove pieces in a random window, refill randomly, accept if not fewer; 240 s, 286k moves): **274**.
(c) Cleverer: the piece has no single-orientation lattice tiling but tiles the plane with 2 pieces per period
    (exact cover on skew tori of area 14, skew.py). Best clipped periodic tiling over lattices/offsets: 284; greedy fill
    of the border: 290; border-focused LS 120 s: **294** (periodic.py, best.txt).
    scipy.optimize.milp on the full placement model (40x40 test, 100 s limit): incumbent only 119 vs LS 196 - plain MILP
    is not a shortcut at this size.
(d) Upper bound: floor(2209/7) = 315.
(e) Judgment: decent. Three tiers (212 / 274 / 294) with integer scores, ~20 values between LS and the bound; solvers
    that find a periodic tiling will differ in how well they repair the border (284..300?). Moderate tie risk inside the
    top tier. Unknown whether 300+ is reachable.
(f) Untabulated: no table found for packing this heptomino in squares; piece chosen from the 67 heptominoes without a
    translation-only lattice tiling (explore.py). Replaced an earlier "distinct squares in 45x45" task, see _rejected/.
