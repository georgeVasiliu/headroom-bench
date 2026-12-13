# snake: longest induced path in Z7 x Z8 x Z9 (504 vertices, 6-regular)

Goal: max |S| with G[S] a path. Counting bound: each v in S has >=4 neighbours outside S,
each outside vertex has <=6 neighbours in S => 4|S|+2 <= 6(504-|S|) => |S| <= 302.
So the absolute ceiling is 302; 2D analogue of this bound is tight (n/2 density).

## 10 approaches
1. **Randomized greedy growth from both ends + iterated local search (ILS)**: state = induced
   path kept as a deque with incremental neighbour counts cnt[]. Move: chop r vertices from a
   random end, regrow greedily with randomised Warnsdorff-like scoring. Accept if not worse.
   Cheap, fast, millions of moves. CHOSEN as the workhorse.
2. **Simulated annealing on the vertex-set representation** with penalty for deg>2 / cycle /
   disconnection; moves add/remove single vertices. Good at global restructuring, needs tuning
   of penalty weights.
3. **Exact-ish DFS/branch&bound extension** from the incumbent: depth-first with node budget,
   trying to extend the current end; move ordering by heuristic; restart on failure. Systematic
   coverage of a neighbourhood, exponential worst case.
4. **Structured construction, lifted 2D-tight pattern**: planes z=0,2,4,6,8 each holding a
   maximum induced path of the 7x8 torus (28 vertices, tight bound), joined by single z-steps.
   Gives 5*28 + connectors ~ 144. Easy seed, far below bound.
5. **"Snake in the box" literature pattern**: a spiral/screw that winds around the torus, using
   full-length axis lines in a screw order so that parallel runs stay >=2 apart. Analytic but
   hard to optimise by hand.
6. **Beam search / limited discrepancy search over the growth tree**: keep the k best partial
   paths by some potential, expand. More systematic than greedy, still heuristic.
7. **Genetic algorithm on path sequences**: crossover by shared prefix/suffix, mutation by chop +
   regrow. Usually weaker than ILS for this kind of problem.
8. **SAT/ILP encoding** (variables: in-S and predecessor/successor pairs; constraints: degree,
   no chords, connectivity) with a hand-written DPLL. Could be exact but too slow to write.
9. **Set-then-repair**: start from a large set with all degrees <=2 (a linear forest) built by
   greedy matching of "cheap" vertices, then join components / break cycles by local surgery.
10. **Tabu search over path rotations (Posa-style)**: at an end, replace the endpoint by another
    vertex adjacent to its predecessor ("slide"), keeping length; combine with chop+regrow.

## Plan
Implement (1) in C with strong incremental data structures, seed with (4) and with random
starts, and if the plateau is bad, add the moves of (10) and the penalty-SA of (2).
Everything verified by verify.py; keep the best path in solution.txt at all times.
