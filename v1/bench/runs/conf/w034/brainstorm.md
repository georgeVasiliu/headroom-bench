# Brainstorm: long induced path in Z7 x Z8 x Z9 (N=504)

Bound: each path vertex has 4 off-path neighbours, each off-path vertex has <=6 path neighbours -> m <= 0.6N ~ 302. Realistic target 230-270.

1. Random greedy walk with restarts (extend head to any legal neighbour).
2. Greedy with "hugging" heuristic: choose move that blocks the fewest new cells (Warnsdorff-like).
3. DFS with backtracking and pruning by free-cell count.
4. Beam search over partial paths with bitmask states (504-bit Python ints), score = fewest blocked cells at equal length. Cheap per-state, large widths feasible.
5. Layered construction: 2D snake (density 2/3 pattern) in every other z-layer, connected through sparse layers (density ~1/3..0.4).
6. Helical/lattice construction: path following a periodic pattern from a perfect-code-like lattice; awkward because 7,8,9 are pairwise coprime-ish and break periodicity.
7. Simulated annealing on path with local moves (corner flips, end regrow, segment reroute).
8. Destroy-and-repair: cut the path's tail/middle segment and re-grow with beam search (LNS).
9. Two-ended growth: extend both head and tail (beam from the tail after the head is stuck).
10. ILP/SAT formulation of induced path — too heavy for 240 CPU-s in pure Python.

Pick: 4 (beam search with bitmasks) + 9 (extend the tail too), then 8 (LNS regrow of a suffix) if budget remains.
