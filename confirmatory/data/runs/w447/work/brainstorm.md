# snake: longest induced path in Z7 x Z8 x Z9 torus (504 vertices, 6-regular)

## Key math (upper bound)
Each vertex lies on exactly 3 "lines" (cyclic coordinate lines): x-lines (72 of length 7),
y-lines (63 of length 8), z-lines (56 of length 9). Sum of line lengths = 3*504 = 1512.
For an induced path S with |S|=m and e_L = #path edges inside line L, k_L=|S cap L|,
r_L = #runs of S in the cyclic line L:  e_L = k_L - r_L, and r_L <= L - k_L
(a full line k_L = L is impossible: it would be a chorded cycle), hence e_L >= 2 k_L - L.
Summing: m-1 = sum e_L >= 2*3m - 1512 = 12m - 1512  =>  11m <= 1511 => m <= 137.
So the target is at most 137; density ~27%.

## Approaches brainstormed
1. Randomized greedy extension (Warnsdorff-style: prefer candidate with fewest free neighbours)
   with random restarts; keep best. Simple, fast, baseline.
2. DFS with backtracking + node budget per restart (depth-first exhaustive from random start),
   keeping global best. Better than plain greedy.
3. Iterated local search: grow path; when stuck, truncate a random suffix and regrow ("ruin & recreate").
4. Tail moves (snake-in-the-box style): when head cannot extend, pick neighbour w of head that is
   adjacent to path vertex v_i, drop prefix v_0..v_i, prepend w -> new path, then regrow.
5. Both-ends growth: when one end is stuck, reverse path and continue growing from the other end.
6. Exact DFS with admissible upper bound pruning derived from the line bound (fractional relaxation
   per line) - probably too weak, but can try with target 137.
7. Simulated annealing on vertex set S with penalty for chords/degree>2 (path repair heuristics).
8. Constructive periodic pattern design (spread-out "half density per line" pattern) then repair.
9. Beam search over partial paths (keep K best partial states by heuristic score).
10. Genetic/GRASP: pool of long paths, crossover by sharing prefixes/suffixes, mutation by regrow.

## Chosen plan
Start with (2)/(1) in C with node-budget DFS + Warnsdorff ordering + restarts, then add (4)+(5)
moves (tail moves / both-end growth) as an iterated local search. Keep best path on disk continuously.
Upper bound 137 gives the stopping target.
