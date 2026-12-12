# Brainstorm: longest induced path in Z7 x Z8 x Z9 torus (504 vertices, 6-regular)

Goal: maximize m = |P| where G[P] is exactly a path (no chords).

## Approach list

1. **Randomized greedy (snake) with Warnsdorff lookahead + millions of restarts.**
   Cheap, gives a baseline. Extend at both ends; pick candidate minimizing its own
   onward-option count. Max over many restarts.

2. **Beam search** over partial paths: keep B best partial paths by score
   (length + alpha * free options at both ends), expand all feasible extensions,
   dedupe. Handles the "stuck early" problem much better than pure greedy.

3. **Iterated local search / large-neighbourhood search (LNS):** take best path,
   delete the last k vertices of one end, then run a DFS (node budget) from the new
   end to regrow; accept if longer; random perturbation + SA acceptance. Since
   subpaths of induced paths are induced, deletion is always valid.

4. **Windowed DFS / limited-discrepancy backtracking from scratch** with node budget
   and randomized branch order, restarting many times.

5. **Layer-decomposition construction:** each x-layer is an 8x9 torus; use a ~50%
   density comb pattern per layer, adjacent layers use (y,z)-disjoint patterns and
   connect through single x-edges at shared positions. Gives ~250 guaranteed.

6. **Algebraic/periodic patterns:** sets defined by a linear form mod k, or staircase
   ("+e_a then +e_b") patterns. Fast to evaluate exactly, gives provable snakes.
   Problem: 7,8,9 are pairwise coprime-ish so diagonals close up badly.

7. **2-independent-set relaxation (max induced subgraph with max degree 2) via local
   search** to estimate the ceiling (upper bound proxy), then try to connect
   components into one path.

8. **Exact DFS with strong pruning** (branch and bound: bound = current length +
   optimistic remaining) - only useful for small sub-problems / certifying.

9. **Simulated annealing on the vertex set** with a "path-ness" penalty (degree>2 or
   >2 components penalized), then repair to a single path.

10. **Path-splicing / reconnection moves:** reverse-suffix moves, "tail transplant"
    (graft a saved tail onto a prefix of another solution), genetic recombination of
    two good paths.

## Chosen plan
Start with (1) to calibrate the scale, then (2) beam search as the main engine
(it parallelizes naturally over many random restarts), then (3) LNS repair on the
best path found to squeeze out the last vertices. Keep (5)/(6) as sanity/fallback
constructions with provable validity.
