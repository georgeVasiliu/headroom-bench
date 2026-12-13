# snake: longest induced path in Z7 x Z8 x Z9 torus (504 vertices, 6-regular, triangle-free)

## Counting upper bound (important!)
For S = vertex set of an induced path with m=|S|: internal vertices have 4 neighbours outside S,
the 2 endpoints have 5. So E(S,comp) = 4(m-2)+10 = 4m+2. Also E(S,comp) <= 6*(504-m).
=> 4m+2 <= 3024-6m => m <= 302.2 => **m <= 302**. Good target/stop signal.

## Structural facts
- No triangles in G. Hence for an induced path, path-neighbours of v_i at distance 2 are never adjacent,
  so a middle vertex can never be deleted and the path re-joined. Only the two ends can change.
- So all local search moves are "pop from an end / push at an end".

## 10 approaches
1. Randomized greedy growth with Warnsdorff tie-breaking + many restarts (baseline).
2. LNS / iterated local search: grow both ends greedily, when stuck pop t vertices from a random
   end (t random, occasionally huge) and regrow. Keeps best. (cheap, O(t) per iteration)
3. Pure randomized DFS with backtracking from a good prefix (node-limited).
4. Beam search over path prefixes, width W, ranked by "number of remaining extension options".
5. Simulated annealing on path with moves {extend at end, retract at end}, temperature on length
   (i.e. accept shorter paths sometimes) - same as 2 with acceptance noise.
6. Two-ended construction: build a path in one half of the torus and another in the other half and
   try to concatenate (join ends if adjacent / no chords).  (join rarely valid; weak)
7. Periodic/pattern construction: tile with 2x2x2 blocks each containing the 5-vertex cube-snake,
   then patch boundaries by hand. Density 5/8=0.625 > 302/504=0.599 so plausibly near-optimal,
   but inter-block chords make hand-patching hard.
8. Layer-by-layer serpentine: induced paths in each 7x8 layer (z=const), offset between adjacent
   layers to avoid vertical chords; target ~60% density per layer.
9. Convert to max induced linear forest via penalty local search on vertex sets (allow several
   components with a penalty, then merge) - essentially min-conflicts.
10. Exact/CP style: no solver available; but we can do exhaustive search on small dimension
    (e.g. DFS on 7x8x2 slabs) to get intuition on achievable density.

## Chosen plan
Start with (2) LNS in C with O(1) incremental bookkeeping (cnt[v] = #path-neighbours), since only
ends can change. Compare with (4) beam search. Then polish best with longer runs of the winner.
Save every improvement to disk.
