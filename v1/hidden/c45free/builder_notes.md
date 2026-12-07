# c45free — builder notes (not for solvers)

## Why this instance
Family: maximum number of edges on n vertices avoiding given short cycles.
Shift: forbidden set {C4, C5} with triangles allowed (not the standard {C4} or girth
conditions {C3,C4}, {C3,C4,C5}), at n = 77. Forbidding C5 rules out the Moore-graph /
polarity-graph type optima of the C4-only problem; allowing C3 means it is not a girth problem.

## What I checked
- Brendan McKay's extremal-graph data page https://users.cecs.anu.edu.au/~bdm/data/extremal.html
  DOES have a table for H = {C4,C5}: n = 4..48 (entries at the top of the range are lower
  bounds only; at n = 48 the page gives ex >= 124). It also has {C4}, {C4,C6}, {C4,C7}, ...,
  girth tables up to n = 64. This is why I moved to n = 77: beyond every table on that page
  (the largest n I saw there for any family is 64). My original candidate (n about 47) was
  inside that table and was dropped.
- Other tables found: {C3,C4} / girth tables (Garnick-Kwong-Lazebnik and successors,
  https://www.dcs.gla.ac.uk/~pat/jchoco/extremal/papers/10.1.1.92.3502.pdf ,
  https://arxiv.org/pdf/1511.08128); recent https://export.arxiv.org/pdf/2503.16839 came up in
  the search, I did not read it in full.
- Nothing found for ex(77; {C4,C5}). Optimum unknown.

## Bounds / near instances
- Upper bound from C4-freeness alone: e <= (n/4)(1 + sqrt(4n-3)) = 355.4, so <= 355. Very loose.
- Near instance: ex(48;{C4,C5}) >= 124 (McKay). Erdős–Simonovits conjecture says asymptotically
  ex(n;{C4,C5}) ~ (n/2)^{3/2} (= 239 at n = 77, heuristic only).
- Bipartite girth-6 graphs are valid here, so published lower bounds for ex(n;{C3,C4,C5})
  are lower bounds for this task; McKay's girth>=6 table stops at n = 64.

## Verification
Exact. 4-cycles via "two vertices with two common neighbours"; then, common neighbours being
unique, 5-cycles a-b-y-w-x via the unique common neighbours of (w,a) and (w,b) for every edge
ab and vertex w. Cross-checked against brute-force DFS cycle search on 400 random small graphs
(248 invalid / 152 valid), plus hand cases (bare C5, bare C4, triangle + C6 valid).

## Scores (all confirmed with verify.py)
- baseline (star K_{1,76}): 76
- greedy (_builder/greedy.py: lexicographic scan of pairs, add when allowed; produces the
  windmill of 38 triangles through vertex 0): 114
- plain random-restart local search (_builder/ls.py: random maximal graph, remove 1-5 random
  edges, refill over all non-edges in random order, accept if not smaller):

  | seed | 30 CPU-s | 240 CPU-s |
  |------|----------|-----------|
  | 1    | 206      | 206       |
  | 2    | 205      | 206       |
  | 3    | 205      | 208       |

## Headroom judgment
Clear, demonstrated headroom from structure: the point-line incidence graph of PG(2,7)
(114 vertices, 8-regular, girth 6) trimmed to 77 vertices by repeatedly deleting a
minimum-degree vertex has 229 edges (_builder/structured.py, verified SCORE 229), i.e. 21
edges above the best 240 s local search (208). No further edge could be added greedily to
that graph, but I did not try to optimize which 37 vertices to delete, nor mixed
constructions with triangles, so 229 is surely not optimal either. Note the plain LS itself
is nearly flat between 30 s and 240 s (205-208): search alone plateaus, structure wins.
Risk: a solver that knows projective-plane incidence graphs gets to ~229 quickly; the
remaining separation above that (smart trimming, adding triangles) is finer.
