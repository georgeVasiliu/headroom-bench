Representations
1. Raw edge set on 77 vertices (2^2926): everything writable, almost all invalid. Hard.
2. Bipartite C4-free graph = partial linear space (points/lines, m+n=77): C5 impossible automatically,
   only constraint is "two points on <=1 line". Objective = incidences (Zarankiewicz z(m,77-m;2)).
3. Induced subgraph of incidence graph of PG(2,q), q=7,8,9 (girth 6 for free): choose 77 of 2(q^2+q+1)
   vertices maximising induced edges. Every candidate is valid; search = swaps. Smallest space.
Smaller relative: known extremal girth-6 graphs (n=14,26,42,62) are exactly plane incidence graphs, and
in-between values are sub-structures of them -> restrict to 3, then relax to 1 for polishing
(add any edge, incl. triangles, not creating C4/C5).
Assumption: optimum is near a sub-plane structure; non-bipartite extras are few.
