# Ledger

- B1 "The piece tiles some rectangle, so a big exact-tiled core + thin border is optimal." **KILLED.**
  Evidence: exact-cover tests on 2x7..14x7, 4x14, 8x14, 14x14, 14x21, 14x28, 21x28, 28x28 found no
  rectangle tiling. A perfect tiling exists only on the 7x14 torus, and that periodic tiling has no
  seam in x mod 7 or y mod 14 that is uncrossed, so no rectangle can be cut out of it.
- B2 "Density-1 packings exist in the plane, so ~315 pieces are reachable on 47x47." **open**
  (LP bound = 315.57, so 315 is not excluded; best found 291.)
- B3 "Plain min-options greedy + greedy-refill ruin&recreate is enough." **KILLED.**
  Evidence: 267 from cold greedy, 284 -> 289 after ~900k greedy-refill moves; plateaued.
- B4 "The 7x14 torus pattern restricted to the board is a strong starting point." **supported.**
  Best translation gives 284 valid pieces (vs 267 greedy).
- B5 "Exact DFS re-solve of a small window (bounded nodes) beats greedy refill." **supported.**
  Evidence: 284 -> 291 in a few seconds with ~2.5 ms/window; greedy refill needed ~1e6 moves for 289.
  (Two bugs found this way: shared static scratch arrays across DFS frames, and an off-by-one in the
  window bounding-box test that read stale free-flags outside the box.)

# Plan that survived
Pattern start -> LNS with exact window DFS. Remaining headroom is in the 5-wide border strips.
