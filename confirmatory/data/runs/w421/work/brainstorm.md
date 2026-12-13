# Problem
Longest induced path ("snake") in the 3D torus grid Z_7 x Z_8 x Z_9 (504 vertices, 6-regular).
Score = number of vertices m.

# Approaches brainstormed
1. **Randomized greedy growth + iterated greedy (ruin & recreate).** Grow a path from a
   start vertex: repeatedly extend an endpoint to a neighbour w with cnt[w]==1 (only the
   endpoint among its neighbours is on the path). Randomize the choice by a cost =
   number of still-free neighbours blocked. Destroy by truncating a random suffix and
   re-grow. Keep global best. Very cheap per move, millions of iterations/sec in C.
2. **Grow-then-slide random walk ("backbite").** Extend an end to a valid w, then drop the
   other end (length constant) to slide the path around; grow whenever possible. Useful for
   escaping local traps but weaker than (1) alone.
3. **Structured serpentine/comb construction.** Boustrophedon rows create chords on a torus
   ((0,y) adjacent to (0,y+1) non-consecutively); a "comb" variant with every-other-column
   breaks could give a decent deterministic baseline (maybe ~120-150). Use as a lower-bound
   seed only.
4. **Simulated annealing on vertex subsets** with penalty for chords + connectivity/length
   objective. Expensive evaluation; slower than (1) in practice.
5. **SAT / ILP encoding** of "induced path of length >= m" and binary search on m. No solver
   available offline; not feasible.
6. **Beam search** over growth states (width W), scoring partial paths by remaining
   extension potential. Moderate cost, could beat plain greedy; good as a refinement.
7. **Exact DFS with pruning** (branch & bound on endpoints). Exponential; hopeless at 504
   vertices, but maybe good for small sub-blocks to validate patterns.
8. **Decomposition into blocks**: solve 7x8x9 as e.g. layers z=const (7x8 torus) and stitch
   paths across layers with a linker column. Fragile chord control; risky.
9. **Genetic / population methods** over path permutations with repair. Similar quality to
   iterated greedy at higher cost.
10. **Iterated greedy + long-tail restart schedule (multi-seed, keep best to disk)**, with
    adaptive destroy size and occasional full restarts. Chosen plan: it is essentially
    approach 1 hardened, gives best quality per CPU second, and saves improvements to disk
    continuously so nothing is lost.

# Chosen
Approach 10 (iterated greedy with randomized cost-weighted extension, adaptive truncation,
occasional fresh starts), implemented in C, saving best path to disk whenever improved.
Theoretical bound: each interior path vertex has 4 neighbours outside the path, so
4m-2 <= 6(504-m) => m <= 302.
