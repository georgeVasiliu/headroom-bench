# polypack: pack the heptomino P into 47x47

P = {(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)} (7 cells, 3x4 bounding box)

## Bounds / invariants
* Area: 2209 = 7*315 + 4  =>  n <= 315.  315 would leave exactly 4 holes.
* mod-2 checkerboard: every copy covers 4 even + 3 odd (or 3+4 after odd translation).
  Board has 1105 even / 1104 odd -> parity alone does not forbid 315 (needs 156..160
  "4-even" pieces).
* 2x2 colouring (x%2,y%2): a copy covers 3,3,1,0 of the four colours; reflections act
  trivially, rotations swap x/y parity. Board counts A=576,B=552,C=552,D=529.
  => useful feasibility check for 315; maybe a stronger (mod 7 / diagonal) invariant.

## 10 approaches
1. **DLX / exact-cover with up to 4 holes** on the whole 47x47: pick first uncovered cell,
   either cover it or (budget permitting) declare it a hole. Add forced-hole propagation
   over the neighbourhood of the last placed piece. Depth 315, ~15k placements.
2. **Tileable-block assembly**: exact-cover search for small rectangles tileable by P
   (7x4? 7x7? 4x7? 7x2? 14x7?), then tile 47x47 out of blocks: 47 = 6*7 + 5, so
   42x47 from 7-wide strips plus a 5x47 strip that must be packed with 33 pieces
   (231 of 235 cells) to reach 315.
3. **Strip decomposition**: find tilings of 7xk and packings of 5xk, 3xk, 2xk strips,
   combine; handle the 5-wide strip with a small exact-cover-with-holes search.
4. **Row-by-row / profile DP** (frontier of height 4 since bbox is 3x4) for width 47:
   frontier is a bitmask, likely too many states, but a 5-wide strip DP is easy.
5. **Randomized greedy + local search (ruin & recreate)**: repeatedly pick the most
   constrained empty cell, place a random piece, then improve by removing k pieces and
   refilling. Maximize piece count.
6. **SAT / ILP by hand**: encode "cell covered at most once", 315 pieces; write a small
   CDCL or use LP/rounding — heavy, no solvers available offline.
7. **Conjecture a periodic tiling** of a 7x(4k) or 47-wide pattern by hand and verify.
8. **Hole-placement search**: enumerate candidate 4-hole sets (guided by colour counts
   A/B/C/D) and run approach 1 on each.
9. **Corner-first backtracking with area/colour pruning** (count how many remaining
   pieces can still fit given colour budgets).
10. **Combine 2+3 with 5**: use exact cover on 47x47 but seed it with a known tiling of
    most of the board (fixed pieces) and search only the leftover region.

## Chosen plan
Start with (2)+(3): cheap exact-cover search for small tileable rectangles tells us the
basic building blocks. Then run (1)/(5) on the leftover strips, and finally attempt (1)
on the whole board with 4 holes (approach 8) since 315 is the theoretical max.
Always save the best packing found to disk.
