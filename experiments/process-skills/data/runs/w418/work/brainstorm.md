# Brainstorm: longest induced path ("snake") in Z_7 x Z_8 x Z_9 (504 vertices, 6-regular torus)

Goal: maximize m = length of induced path. Need a valid set S with G[S] = path.
Key structural fact: S must satisfy: every v in S has 1 or 2 neighbours in S, exactly two
have 1, and G[S] connected acyclic. Equivalently: pick path v1..vm; then all vertices that
are neighbours of the path but not on it are "blocked" (unusable), the rest is free.

Approaches considered:

1. **Greedy growth with random restarts (single-ended).** Maintain used set and blocked set
   (neighbours of used). At the current endpoint, pick among free neighbours with a
   Warnsdorff-like score (e.g. maximize #free neighbours of the new endpoint). Restart from
   random vertices many times, keep best. Cheap, gives a solid baseline.

2. **Bidirectional greedy (deque, grow from the end with fewer options).** Same as (1) but the
   path has two live endpoints; choose the endpoint with fewer free neighbours first. This
   avoids wasting the second endpoint's potential and usually gains a lot over (1).

3. **DFS / backtracking with heuristic move ordering + time budget.** Extend (2) to a DFS:
   on dead end backtrack, re-order candidates randomly, keep global best. Effectively
   iterated deepening over the tree of greedy snakes; strong for snake-in-the-box.

4. **Large-neighbourhood search (ruin & recreate).** Keep the best path, cut a random suffix
   (or a random window), regrow with randomized greedy; accept if not worse (simulated
   annealing acceptance). Cheap and often reaches near-optimal for grid snakes.

5. **Pattern / periodic construction.** Design a periodic "weave" motif (e.g. in 2D torus
   snake layers with period 3 or 4) and extrude/stack it in z with connectors. Guaranteed
   validity by construction, length computed exactly; good for a provable-ish floor.

6. **Layer-by-layer (2D slices).** Solve long induced cycles in 7x8 torus slices, then join
   consecutive slices with small connectors. Bookkeeping of blocked cells makes this fiddly,
   but gives structured long snakes.

7. **Integer programming / SAT on a coarse relaxation.** Too big (504 vertices, path
   constraints) for exact solve in budget, but could solve per-slab subproblems. Rejected.

8. **DP over one dimension (transfer matrix).** Width would be 7*8=56 per slice -> state space
   astronomically large. Rejected.

9. **Simulated annealing on a fixed-length candidate path with 2-opt / tail-move moves.**
   Moves: re-route a segment so the induced property is restored (like "path relinking").
   More complex move validity checks; approach (4) dominates it in simplicity.

10. **Upper-bound reasoning for guidance.** Cheap bounds (parity/colour arguments, packing
    arguments on 2x2x2 blocks) to know when to stop optimising. A 2x2x2 block in the torus
    can contain at most 4 path vertices? (In a 2x2x2 cube = C4xC4xC4 sub-cube... actually a
    2x2x2 block is a K_{2,2,2}-ish? no, it's a 3-dim hypercube Q3 without wrap edges plus
    wrap edges between the two faces in each direction: in a 2x2x2 block of the torus each
    vertex has degree 3 inside -> the block is Q3. An induced path in Q3 has at most 5
    vertices (Hamiltonian path of Q3 = 8 is not induced; max induced path in Q3 is 4? Let's
    check: 0-1-3-2-6? 2-6 adjacent yes; 0-3? no. Path 0,1,3,7,5? 0-5? no. Longest induced
    path in Q3: 5? e.g. 0-1-3-2-6-4? 2-4? not adjacent (differ 1 bit? 2=010,4=100 differ 2)
    hmm 6-4 adjacent, 2-4 no. 0-4? no. So 0,1,3,2,6,4 = 6 vertices, check non-consecutive
    adjacency: 0-1 ok,1-3 ok,3-2 ok,2-6 ok,6-4 ok; 0-3 no,0-2 no,0-6 no,0-4 no,1-2 no,
    1-6 no,1-4 no,3-6 no(3=011,6=110 differ 3),3-4 no,2-4 no. Valid! So 6 in Q3.) Since
    blocks overlap, not a clean bound. Just use it as sanity check, not a real bound.

Chosen plan: (2)+(3)+(4) hybrid implemented in C: bidirectional randomized greedy DFS with
time budget and best-so-far checkpointing, plus LNS refinement of the incumbent.
