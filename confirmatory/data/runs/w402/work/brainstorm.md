# Brainstorm: longest induced path in Z_7 x Z_8 x Z_9 (504 vertices, 6-regular)

Approaches considered:

1. **Randomized greedy + many restarts (Warnsdorff-ish tie-breaking).**
   Grow from a random start, always extend to a neighbour of the current endpoint that has no
   other neighbour already in the path. Random tie-breaking, millions of restarts in C.
   Cheap, gives a good baseline fast.

2. **Ruin & recreate / iterated local search on the path.**
   Keep best path; repeatedly chop a random suffix (last k vertices), then re-grow greedily
   with randomness; accept improvements. Converges to much better local optima than plain
   restarts, and reuses good structure.

3. **Beam search over partial paths.**
   Keep B partial induced paths, expand all legal extensions, prune by length + a lookahead
   heuristic (number of still-addable successors). Can be much stronger than plain greedy but
   memory/time hungry; good for polishing.

4. **Limited-discrepancy DFS / backtracking with a node budget.**
   Depth-first search from good prefixes, prune when current length + optimistic bound <= best.
   Bound is weak (max ~302) so exhaustive search is hopeless; only useful as a local repair.

5. **Layer-wise construction (z-slices).** Each z-slice is a 7x8 torus. Take a 2D snake of
   ~28 vertices per slice whose (x,y) projection is disjoint from the neighbouring slices'
   projections except at the joining vertex. Gives ~9*28 = 252 by hand; can be refined with
   connections between slices and hand-tuned patterns. Good sanity/upper-lower reference.

6. **Boustrophedon / comb patterns in 3D.** Fill "planes" of one coordinate with parallel
   runs separated by 2 in an orthogonal coordinate, alternating the separating coordinate
   between consecutive planes. Pattern-based; verifiable by script; usually a few percent
   below the search results.

7. **SAT / ILP formulation** (max induced path as degree/connectivity constraints) and solve
   with a hand-written DPLL or local search over the 504 booleans + order variables.
   No external solver available; encoding a max path needs flow variables -> large. Skip.

8. **Simulated annealing on a permutation of a candidate vertex subset.** Move = swap a used
   vertex with an unused one, penalize non-path structure. Objective is very rugged;
   typically worse than approach 2 which keeps feasibility at all times.

9. **"Double-ended growth with lookahead":** grow both endpoints, each step choosing the
   candidate that minimizes the number of blocked neighbours (maximize future freedom),
   occasionally re-grow the shorter side. Cheap improvement to approach 1.

10. **Genetic / population of paths with crossover at a common prefix**, plus mutation by
    suffix rebuild. More machinery than 2 for likely similar gains; keep as backup.

**Chosen plan:** implement (1)+(2) in C (fast, millions of operations per second), i.e.
randomized greedy restarts combined with ruin & recreate ILS from the incumbent best, adding
the lookahead tie-break from (9) and periodic beam-search polishing (3). Save the best path to
disk whenever it improves, and keep solution.txt current.
