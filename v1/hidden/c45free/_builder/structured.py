# Builder-only headroom probe: induced subgraph of the point-line incidence graph
# of PG(2,7) (bipartite, girth 6 => no C4, no C5), trimmed to 77 vertices by
# repeatedly deleting a minimum-degree vertex.
import sys, os, itertools
sys.path.insert(0, os.path.dirname(__file__))
from common import *
q = 7
def norm(p):
    for c in p:
        if c: 
            inv = pow(c, q - 2, q); return tuple(x * inv % q for x in p)
pts = sorted({norm(p) for p in itertools.product(range(q), repeat=3) if any(p)})
P = len(pts)
adjs = {i: set() for i in range(2 * P)}
for i, p in enumerate(pts):
    for j, l in enumerate(pts):
        if sum(a * b for a, b in zip(p, l)) % q == 0:
            adjs[i].add(P + j); adjs[P + j].add(i)
while len(adjs) > N:
    v = min(adjs, key=lambda x: (len(adjs[x]), x))
    for w in adjs[v]: adjs[w].discard(v)
    del adjs[v]
idx = {v: i for i, v in enumerate(sorted(adjs))}
adj = [0] * N
for v in adjs:
    for w in adjs[v]: adj[idx[v]] |= 1 << idx[w]
print("structured (trimmed PG(2,7) incidence)", len(edges_of(adj)))
# then greedily add any further allowed edges
for u in range(N):
    for v in range(u + 1, N):
        if can_add(u, v, adj): adj[u] |= 1 << v; adj[v] |= 1 << u
print("after greedy completion", len(edges_of(adj)))
write(adj, os.path.join(os.path.dirname(__file__), 'structured.txt'))
