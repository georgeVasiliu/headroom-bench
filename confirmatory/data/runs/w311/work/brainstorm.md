# Problem: longest induced path ("snake") in Z7 x Z8 x Z9 torus, 504 vertices, 6-regular.

Upper bound (degree counting): path of length m has 4m+2 edges leaving S, and complement
(504-m vertices) can absorb at most 6 each => 4m+2 <= 6(504-m) => m <= 302.
So scores in the 200-300 range are the plausible region.

Key structural facts:
- An induced path's endpoints have exactly ONE neighbour inside S (no Posa rotations exist!),
  so local moves must destroy/rebuild, not rotate.
- Best constructions likely look like a "coil": a dense snake whose complement is a sparse set
  of near-isolated vertices each almost surrounded by path vertices.

## 10 approaches
1. Randomized greedy construction + restarts (Warnsdorff-style next-vertex choice, random ties).
2. Truncated DFS with backtracking at the tip (greedy dive + limited backtracking), restarts.
3. Iterated local search / large-neighbourhood search: cut k vertices from one end of the best
   path, regrow with randomized greedy; accept improvements (and sideways moves).
4. Beam search over partial induced paths (width B, dedup by end-state), score = growth potential.
5. Simulated annealing on a fixed-length vertex sequence with penalty for chords / non-adjacent
   consecutive pairs; drive cost to 0, then increase length.
6. Tabu search on sequence with penalty (classic snake-in-the-box approach).
7. Exact/heuristic branch-and-bound with connectivity+degree pruning (hopeless at 504 vertices,
   but useful as an upper-bound sanity check on small subgrids).
8. Periodic-pattern ("coil") constructive design: derive a repeating motif along one axis and
   hand-tune the boundary rows; combine with (3) for polishing.
9. Profile/broken-profile DP over slices (state = frontier usage + connectivity); too large for
   full width but usable as an exact sub-solver on 2-slice-wide windows for improvement moves.
10. Genetic / population method: crossover of two long paths (keep common prefix, repair by
    greedy regrowth) + mutation (random cuts).

## Chosen plan
Primary: (2)+(3) hybrid implemented in C for speed: truncated DFS (Warnsdorff ordering,
randomised) for construction, plus ruin-and-recreate ILS from the incumbent best, with the best
solution flushed to disk continuously.  Fallback/companion: (4) beam search with the same
incremental add/remove machinery.  Compare empirically and keep the best.
