# Brainstorm: longest induced path in Z7 x Z8 x Z9 (504 vertices, 6-regular torus)

1. **Randomized DFS with restarts (greedy + limited backtracking).** Grow a path from a
   random start; at each step only vertices with exactly one path-neighbour are legal
   extensions. DFS with a node budget per restart, random child order, keep best. Simple,
   fast in C, good baseline.

2. **Iterated local search / large-neighbourhood search.** Take best path, cut off a random
   suffix (or prefix after reversing), regrow with randomized DFS. Escapes local optima
   without losing the good structure. (Chosen as primary engine.)

3. **Simulated annealing on path with add/remove/slide moves.** Maintain induced-path
   invariant, moves: extend end, retract end, replace tail segment. Noisy, needs care.

4. **Beam search over endpoint states.** Keep W best partial paths scored by
   (length, #free neighbours of endpoint), expand all legal moves, prune. Good for
   avoiding dead ends; memory heavy.

5. **Constructive macro patterns.** Layered 2D snakes on every second z-plane
   (density ~ (1/2)*(2D density)); or diagonal 3D staircases with periodic offsets.
   Gives a guaranteed floor plus a good seed for local search.

6. **Counting bound + exact DP on thin slabs.** Upper bound 4m+2 <= 6(504-m) => m <= 302.
   Transfer-matrix DP over slices is exponential in slice size (72) -> infeasible, but
   smaller sub-torus experiments can reveal the asymptotic density and optimal motifs.

7. **Warnsdorff-style heuristic (prefer candidate with fewest onward moves) + random
   tie-break**, common winner for knight's-tour style filling problems; may fill greedily
   but tends to trap itself; use with restarts and occasional anti-Warnsdorff moves.

8. **Genetic / path-relinking.** Recombine two good paths (shared prefix) and repair.

9. **Exact DFS with pruning for small analogues** (e.g. Z4xZ5xZ6) to learn optimal
   density/patterns, then scale pattern up to 7x8x9.

10. **Ant-colony / reinforcement on edges** biasing toward vertices with many unvisited
    neighbours, with restarts. Cheap to add on top of (1).

Chosen: (2)+(1) hybrid in C (ILS with randomized DFS, front/back regrowth), seeded and
cross-checked with (5)/(9) insight; fall back to (7)/(4) if stuck.
