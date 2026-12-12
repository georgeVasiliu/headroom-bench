# Ledger (final)

B1 "periodic rectangle tiling is enough" — KILLED: no a x b rectangle (a,b<=30, 7|ab) is tileable.
B2 "area bound 315 not obstructed fractionally" — SUPPORTED: LP optimum = 315.5714 = 2209/7.
B3 "the piece cannot tile the plane (so density <1)" — KILLED: the 7x14 *torus* tiles
   (found by DFS, 12498 nodes).  So density 1 is attainable periodically.
B4 "clipping the 7x14 periodic tiling into 47x47 + greedy fill + LNS beats generic LNS"
   — SUPPORTED: 267 (LNS from scratch, 158k moves, strong local opt) -> 283 (best of 98
   offsets of the clipped periodic tiling) -> 290 (greedy fill of the leftover border
   strips).  LNS on top of 290 found no further gain in ~100k moves.
B5 "LNS repairs must include windows with zero removed pieces" — SUPPORTED (bug found:
   empty windows were skipped, so border strips were never filled; fixing it gave +7).

Final: 290 copies.  Upper bound 315.
