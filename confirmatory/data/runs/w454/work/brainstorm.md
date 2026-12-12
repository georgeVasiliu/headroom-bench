# Brainstorm: longest induced path in the 7x8x9 torus grid (504 vertices)

Goal: maximize m = length of an induced (chordless) path in Z7 x Z8 x Z9 (6-regular, 504 verts).

Approaches considered:

1. **Randomized greedy (Warnsdorff-style) with many restarts.** Walk from a start vertex; a
   vertex w may be appended to endpoint v iff w is unvisited and its only already-used
   neighbour is v. Among candidates pick randomly, biased by a heuristic (fewest remaining
   free neighbours first). Millions of restarts in C; keeps best. Very cheap per step
   (O(6) update). Good baseline lower bound.

2. **DFS with limited backtracking ("greedy + backtrack budget").** Same extension rule, but
   allow returning and trying other candidates up to a node budget; restarts with different
   random seeds / start vertices. Usually much better than pure greedy. Cheapest big win.

3. **Branch and bound with a connectivity upper bound.** At node (path S, endpoint v), every
   future vertex must be unvisited and have zero neighbours in S, so the remaining path lives
   in the component of v in G[{v} u {u unvisited : cnt(u)=0}]. bound = |S|-1+compsize. Prune if
   bound <= best. Exponential but with symmetry fixing (below) and a strong incumbent it may
   prove/approach optimum. Bound costs O(504*6), so apply selectively.

4. **Symmetry reduction.** Translation group is transitive => fix v1=(0,0,0). Stabilizer is
   the 8 coordinate negations => first step has 3 orbits: +x, +y, +z. So only 3 canonical
   directed starts instead of 3024. Factor ~1000 reduction for exhaustive search.

5. **Iterative deepening / depth-first with restarts ordered by decreasing target.** Start
   from the incumbent, only accept improvement; use approach 2 with budget proportional to
   gap to a guessed optimum.

6. **Local search on a long path: endpoint rerouting ("tail flip"/"path exchange").** When the
   endpoint is stuck, try to break the path near the end (remove k vertices) and re-grow;
   or re-route a suffix by removing a vertex and re-connecting. Cheap improvement moves.

7. **Simulated annealing over permutations.** Order of vertices as a path; penalty for
   non-adjacency/chords; moves = swap/segment reversal. Usually inferior to constructive DFS
   for snake problems but could escape plateaus. Rejected as primary.

8. **SAT/ILP formulation.** Model induced path with ordering variables (MTZ) or flow with
   chord constraints; needs a solver (none installed, no network). Rejected, but the
   connectivity bound is essentially the LP-free version of it.

9. **Structured construction (serpentine layer scan).** Snake each 7x8 layer in z, then join
   layers with corner turns; adjust to kill chords. Gives a decent explicit construction and
   intuition on achievable density (~60-70% of vertices), useful as a sanity lower bound.

10. **Beam search / limited-width frontier search** over (path, endpoint) states keeping top-K
    partial paths by length + heuristic estimate of remaining reachable area. Between
    approaches 2 and 3 in cost; good when DFS thrashes.

Chosen plan: implement (1) and (2) in C for a fast strong incumbent, then add (3) with (4) to
push toward the optimum, saving improvements to disk continuously. Also run (6) as a cheap
post-processing improvement.
