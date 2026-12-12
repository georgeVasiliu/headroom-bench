# Problem: longest induced path ("snake") in torus grid Z7 x Z8 x Z9 (504 vertices).

Approaches brainstormed:

1. 3D staircase helix (steps x,y,z repeating) - induced but self-intersects at 191. Gives baseline 191.
2. Exact DFS over all induced paths starting at a fixed vertex (vertex-transitivity lets us fix
   start = (0,0,0) and first step = (1,0,0)), with the upper bound s + #{v: not in S, no neighbour in S} + #cands - 1.
   Prunes hard late but shallow tree is exponential. -> used as one engine, reached 195.
3. Iterated local search: keep best path, truncate a suffix (random length), regrow greedily with
   randomized Warnsdorff ordering; accept improvements. Cheap per iteration -> many iterations.
4. Same as 3 but with reversal of the path (so the "other" end is perturbed).
5. Column-arc construction: one z-arc per (x,y) column, path traverses columns in a Hamiltonian
   order of the 7x8 torus, heights chain h_{i+1}=h_i+(L_i-1) mod 9. LP bound gives sum L <= 252.
   Requires all non-consecutive torus edges to have disjoint arcs -> hard constraint satisfaction.
6. Layered construction: 9 z-layers, each with an induced path in the 7x8 torus, consecutive layers
   xy-disjoint except connectors. Caps near 200.
7. Rotation / reconnection moves (snake-in-the-box style): v1..vi, u, vm, v_{m-1},..,v_{i+1} keeps
   length but changes structure, enabling further extension.
8. Theoretical bound: cut(A,B)=4m+2 and 4m+2 = 6(504-m) - 2 e(B) => e(B) = 1511-5m, so m<=302 and
   high m needs the complement to be almost an independent set. Gives target range 200-260.
9. Simulated annealing on (path, lengths) of the column-arc model.
10. Greedy multi-start with different tie-break randomness + keeping the longest of many runs.

Chosen: combine 2 (DFS with bound), 3+4 (ILS with truncate & regrow, both orientations) and 7
(rotation moves) - all cheap and they share the same incremental data structures.
