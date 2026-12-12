# Problem: longest induced path in C7 □ C8 □ C9 torus (504 vertices, 6-regular)

Goal: subset S of vertices whose induced subgraph G[S] is a path; maximize |S|.
Equivalently: find a path sequence with no chords (each path vertex uses exactly 2 of its
6 neighbours inside S, endpoints 1).

## 10 approaches

1. **Randomized greedy growth + restarts (C).** Grow from a random start; at each end
   pick uniformly among unused vertices whose only path-neighbour is the endpoint.
   Thousands of restarts. Cheap baseline, gives scale of the optimum.

2. **Iterated local search / ruin-and-recreate on the tail.** Keep best path; keep a random
   prefix (or drop last k vertices from one end), greedily re-extend with random choices;
   accept if longer (or equal, to diversify). Very effective for such "snake" problems.

3. **Beam search over partial paths.** Beam of B partial paths, dedupe by endpoint+visited
   hash; expansion via all valid extensions. More thorough than greedy but memory heavy.

4. **Penalty / min-conflicts local search on a vertex set.** Fix target size k; represent
   set S; cost = sum over vertices of max(0, deg_S - 2) + (components/cycle penalty);
   simulated annealing with add/remove/swap moves. Needs good cost function (hard to keep
   "path" structure), but allows escaping greedy dead ends.

5. **2-opt / path-reversal moves on a full path.** Standard TSP-like moves: reverse a
   subpath, move a segment, "or-opt"; accept only if all chord/adjacency constraints hold.
   Combined with (2) it is a strong local search.

6. **Structured construction (theory).** Serpentine patterns: use 2D-slice snakes in
   C7□C8 stacked along z with offset shifts, so consecutive slices connect at the ends and
   adjacent slices are laterally shifted to avoid chords. Then optimize the parameters
   (offsets, slice order) by search. Gives a principled upper-bound-ish construction.

7. **Exact DP over a frontier (transfer matrix).** Sweep z, state = pattern of the 56-vertex
   slice with connectivity. 3^56 states — infeasible exactly, but a *restricted* DP
   (only "snake-like" patterns, few per slice) can be searched exhaustively over slice
   sequences: promising and gives provable optimality inside a structured class.

8. **SAT/ILP formulation.** Max |S| s.t. G[S] is a path — needs a solver; none installed
   and 240 s CPU is far too little. Skip, but use ILP-style upper bound reasoning by hand.

9. **Random restarts of DFS with limited backtracking.** Depth-first search from a random
   start, randomized neighbour order, prune at small depth, restart. Explores the
   "dead-end" structure better than pure greedy.

10. **Genetic / population method.** Population of paths; crossover by shared prefix,
    mutation by ruin-and-recreate; diversity by hashing the vertex set.

## Choice
Start with (1) to get a scale, then invest in (2)+(5) with heavy randomization in C
(fast, many iterations, always keep the best on disk). Use (6)/(7) insight to sanity-check
whether the local search is near a structural limit, and (3) as a final polish.
