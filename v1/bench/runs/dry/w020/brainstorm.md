# Brainstorm: max edges, 77 vertices, no C4, no C5

Reference scale: Erdos-Simonovits heuristic (n/2)^{3/2} ~ 239 for n=77.

1. Friendship graph (38 triangles through a hub): 114 edges. Weak baseline.
2. Incidence graph of PG(2,5) (62 vertices, 186 edges, girth 6) plus 15 attached vertices.
3. Induced 77-vertex subgraph of the PG(2,7) incidence graph (114 v, 456 e), subset chosen by simulated annealing on induced edge count.
4. Same from PG(2,8) (146 v, 9-regular) or PG(2,9) (182 v, 10-regular): higher degree but more to delete.
5. Affine plane AG(2,7): 49 points + 28 lines (4 parallel classes) = 196 edges.
6. Polarity graph ER_q minus edges to kill C5 (polarity graphs are C4-free but full of C5): likely loses too much.
7. Greedy random edge insertion with C4/C5 checks from scratch: typically ~15-20% below algebraic.
8. Edge-level local search (remove 1, add 2) from a good start, allowing triangles/non-bipartite edges.
9. Generalized quadrangle incidence graphs (girth 8) - too sparse for this n.
10. Cayley/circulant graphs on Z_77 with a connection set avoiding short relations (Sidon-like B_2/B_5 sets): degree limited to ~4-6.

Pick: 3+4 (SA-selected induced subgraph of projective plane incidence graphs, q=7,8,9 via Singer difference sets),
followed by 7/8 as post-processing (greedy augmentation with any edge, incl. non-bipartite, then remove-1-add-2 search).
