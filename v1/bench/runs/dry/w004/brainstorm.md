# Brainstorm: trisection-free subsets of 23x23

Reformulation: forbidden = {Q, Q+d, Q+3d} for any nonzero integer vector d. About 30.8k triples on 529 points
(3-uniform hypergraph, ~175 triples per vertex). Goal = max independent set.

1. Product A x A with A a 1D set free of {x, x+d, x+3d}. Valid, but only ~(12)^2 = 144.
2. Residue colouring: keep points with L(x,y) = ax+by mod 4 in {0,1} ({0,1} is free mod 4 for e != 0); density 1/2,
   then repair the triples whose d lies in the kernel lattice of L.
3. Same with other moduli (5, 7, 8, 13) and exhaustive search for best free residue set T and form L.
4. Convex/annulus sets: points in a thin annulus or near a strictly convex curve contain few collinear 1:2 triples.
5. Behrend-style: points on a sphere-like quadric x^2+y^2 = c mod m (no 3 collinear on a conic).
6. Greedy randomised construction (add vertices in random order when not blocked), many restarts.
7. Local search on the hypergraph: valid set, blocking counts cnt[v], (1,1)-swaps on plateau with tabu, free adds. 
8. Simulated annealing with penalty for violated triples at fixed target size k, increase k on success.
9. ILP / SAT exact or LP-guided rounding (no solver guaranteed available; too costly in 240 s of Python).
10. Symmetry-restricted search (invariant under 180-degree rotation / reflections) to shrink the search space 2-8x.

Pick: 7 (tabu plateau local search with incremental blocking counts), seeded both randomly (6) and from the
mod-4 structured set (2). Cheap per move in pure Python, always-valid states, saves best to disk as it goes.
