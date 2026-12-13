# Problem: longest induced path ("snake") in torus grid Z7 x Z8 x Z9, 504 vertices, 6-regular.

Goal: maximize m. Counting bound: 6m = 2(m-1) + cross, cross <= 6(504-m)  =>  m <= 302.

## Approaches
1. **Randomized greedy + iterated local search (ILS)**: maintain path as deque; extend at ends
   with candidates w (not in S, cnt[w]==1); when stuck, "kick" by removing r vertices from an end
   and re-extending. Keep global best. Cheap, millions of iterations. (main plan)
2. **Warnsdorff-style heuristic variants** in extension choice (min/max onward options), plus
   lookahead-1 scoring; compare empirically.
3. **DFS with backtracking** from best solution, limited node budget, first-improvement.
4. **Simulated annealing over vertex sets** with penalty for chords/degree violations; repair to path.
5. **Structured construction**: stacked 2D serpentines with gaps in z (z in {0,3,6}) - gives ~115,
   useful as a seed/upper reference but weak.
6. **Posa rotations** - useless here: for a valid induced path the order is forced (G[S] is a path),
   so rotations cannot change anything.
7. **2-opt / segment-reversal + set-change hybrid**: remove a middle segment, reattach using a free
   vertex with exactly 2 path neighbours (never gains length, but good diversification).
8. **Genetic / memetic**: population of paths, crossover by path-relinking of shared prefixes. Heavy.
9. **Exact-ish branch and bound with the degree-counting bound** to prove near-optimality for small
   sub-blocks; not for 504 vertices.
10. **Big-kick restarts from best** (remove a long random suffix, random greedy re-extension) with
    acceptance of equal-length states (plateau walking).

Chosen: (1)+(2)+(10) in C, time-boxed, saving best to disk continuously.
