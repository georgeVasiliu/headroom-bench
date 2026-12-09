# c45free — most edges on 77 vertices with no 4-cycle and no 5-cycle

## Task
Construct a simple undirected graph on the vertex set {0, 1, ..., 76} (77 vertices) that
contains **no cycle of length 4 and no cycle of length 5** as a subgraph (not necessarily
induced). Cycles of any other length, including triangles, are allowed.

Here a cycle of length k is a sequence of k pairwise distinct vertices v_1, ..., v_k such
that v_1v_2, v_2v_3, ..., v_{k-1}v_k, v_kv_1 are all edges.

**Score = number of edges** (higher is better).

## Solution file format
Plain ASCII text, one edge per non-empty line, two integers separated by a space:

    u v

with 0 <= u, v <= 76 and u != v, written with digits only. Each edge may be listed only once
(`u v` and `v u` are the same edge; listing an edge twice makes the file invalid). Loops are
invalid. At least one edge is required. File size at most 200000 bytes.

## Scoring
`python3 verify.py solution.txt` prints `SCORE <number of edges>` or `INVALID <reason>`.
The verifier checks exactly that the graph has no 4-cycle and no 5-cycle.
