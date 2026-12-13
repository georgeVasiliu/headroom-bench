# Longest induced path in Z7 x Z8 x Z9 torus (504 vertices, 6-regular)

Goal: maximize m. Score = m. Upper bound thoughts: for a set S inducing a path,
e(S,V\S) = 4m+2, each outside vertex covers <=6 of those, so 504-m >= (4m+2)/6
=> m <= 302. Real optimum is probably ~200-260. So heuristics must be strong.

Approaches considered:
1. Random greedy construction (Warnsdorff / min-onward-options tie-breaking) + many restarts.
   Cheap; gives baseline. Alone probably ~150-200.
2. Iterated local search on the path: pop k vertices from one end, greedily regrow with
   randomized Warnsdorff, accept if not shorter (SA acceptance), revert otherwise.
   Moves are O(6) each thanks to cnt[] = #path-neighbours per vertex. Very fast, big iteration count.
3. Ruin & recreate / large neighborhood: pop a long suffix, do a depth-limited DFS
   reoptimization of the tail (exact best extension of bounded length) instead of greedy.
4. Penalty-based simulated annealing over vertex subsets S: score |S| - lambda*(excess degree
   + components-1 + cycle excess). Needs connectivity maintenance; slower per iteration.
5. Max independent-set-style / "blocking set" analysis: derive an upper bound, use it to know
   when to stop. Not needed for scoring, only for guidance.
6. Structured/constructive patterns: serpentine (boustrophedon) sweep through layers, then
   patch the seams. Deterministic, likely suboptimal but a good seed for ILS.
7. Two-ended growth: always extend the end with fewer options (like Warnsdorff on both ends).
   Better than single-ended greedy.
8. Genetic/EA over paths: crossover of two snakes (common prefix + repair). Expensive, meh.
9. Reverse-move search ("backbite"-like): for induced paths a tail-reversal creates a chord,
   so only shrink/extend moves are legal; confirm by proof -> rules out naive backbite.
   (Check: new path v0..vi, vm..v(i+1) has chord (vi, v(i+1)).) So approach 2/3 are the right ones.
10. Beam search over path states (keep B best partial paths, expand by extension, dedupe by
    endpoint pair + used-set hash). Memory heavy but could beat greedy substantially.

Chosen: (1)+(2)+(7) implemented in C for speed, with SA acceptance, occasional long ruin,
restarts from best, periodic exact DFS re-optimization of a short tail (3) if time allows.
Save best path to disk on every improvement so nothing is lost.
