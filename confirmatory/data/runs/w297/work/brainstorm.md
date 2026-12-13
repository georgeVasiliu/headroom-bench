# Brainstorm: longest induced path ("snake") in Z7 x Z8 x Z9 torus (504 vertices)

1. **Bitset DFS with forbidden-set (classic snake-in-the-box search).** Keep path, maintain
   `forbidden` = all vertices adjacent to any path vertex; new vertex must be in
   `adj[last] & ~forbidden`. Add randomized move ordering + many restarts, keep best. Simple,
   always valid, depth-limited by time. Prone to huge search trees, needs good ordering.

2. **Greedy + randomized restarts (Warnsdorff-like).** At each step pick the candidate that
   minimizes the number of newly forbidden vertices (least-constraining value). Millions of
   restarts in a few seconds; keep the best. Very cheap, good baseline.

3. **Iterated local search / "backbite" on induced paths.** From a long path, repeatedly take an
   endpoint, walk to a vertex at distance 2-3 not adjacent to the rest, splice it in; plus
   randomized endpoint rotations (reverse prefix/suffix) and segment reversals, accepting moves
   that do not create chords. Escape local optima by random kicks.

4. **Penalty-based simulated annealing on vertex sets.** State = set S. Objective
   |S| - lambda * (#vertices with deg_S>2) - mu*(#components-1) - nu*(cycles). Moves: add /
   remove / swap a vertex. Then "extract" a path from the best near-feasible set. Flexible,
   works well on grid-like instances.

5. **Layer decomposition of the 3D torus.** Use the fact that each z-layer is a Z7 x Z8 torus.
   Build 2D induced-path patterns per layer (density ~2/3) and connect consecutive layers with
   z-steps, choosing layer patterns complementary so that no (x,y) column is used twice in
   adjacent layers (avoids z-chords). Structured, provably chord-free, no search needed.

6. **"Staircase / diagonal drift" pattern.** Path of the form (x0+i, y0+i, z0+i) with occasional
   doublings; a monotone staircase in the torus is chord-free until it wraps. Generalize to
   triple-staircases to raise density. Cheap to evaluate but probably low density.

7. **Exact CP/DFS with strong pruning (components + degree bound).** Upper bound: remaining
   vertices that could still join; prune when current+UB <= best. Only feasible for the 2D
   sub-problems (56/72 vertices) to learn the true 2D optima, which inform approach 5.

8. **Row/column "comb" construction in 2D, extruded to 3D.** Take full lines in one direction,
   connectors in a sparse set of lines; e.g. every third line full -> density 2/3. Then extrude
   along the third axis using the same trick with the third coordinate.

9. **Genetic / evolutionary search on "path orderings"**: represent a solution by a Hamiltonian-ish
   permutation and repair it (drop vertices that create chords) -> greedy induced subsequence;
   crossover + mutation. Cheap fitness evaluation via bitsets.

10. **DP over "frontier"/profile.** Process the torus layer by layer (e.g. by x), maintaining the
    state of the path crossing the frontier (which vertices on the frontier are path vertices and
    their local degrees). Exact but state space huge; only practical for thin slabs — useful as
    a sub-routine for 2D optima or for checking small cross-sections.

**Chosen plan:** Combine (1)/(2) as the workhorse — a fast randomized greedy with
least-constraining-value ordering plus a bitset DFS with restarts — and use (5)/(8) structured
constructions to seed the search and to check that the heuristic is not far from the
layer-decomposition bound. Investigate the 2D optimum (approach 7 on Z7xZ8) to calibrate.
