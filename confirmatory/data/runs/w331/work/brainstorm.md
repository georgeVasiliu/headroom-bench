# Result: 215 — OPTIMAL

Solution in /work/solution.txt, verified `SCORE 215`.

## Optimality proof
Let P be an induced path with m >= 2 vertices in G (6-regular, 504 vertices).
* Each interior vertex of P has exactly 4 neighbours outside P, each endpoint 5, hence
  e(P, V\P) = 4m + 2.
* The neighbourhood N(u) of any vertex u induces three disjoint edges {(u+e_i, u-e_i)},
  so an independent set inside N(u) has size <= 3. Since P is induced, the neighbours of u
  that lie in P form an independent set, so every outside vertex has at most 3 neighbours in P.
  Hence e(P,V\P) <= 3(504 - m).
* 4m + 2 <= 1512 - 3m  =>  7m <= 1510  =>  m <= 215.

## Search method that found it
Simulated annealing over sets S with G[S] of maximum degree <= 2 (so S is a disjoint union of
paths), maximising |S| - 3*(#components - 1). Moves: extend at a random endpoint (possibly
merging two path fragments), remove a random vertex (possibly splitting a fragment), and
remove+reinsert. A component-splitting removal plus a merging addition is exactly the kind of
move plain DFS cannot do, which is why this reached the optimum when the greedy/ILS search
stalled at 184. Final annealing schedule: T from 0.9 to 0.15 over 45 s (≈ 9.4e8 moves).
