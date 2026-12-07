# lexicographic greedy: add each pair (u,v) in order if allowed
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from common import *
adj = [0] * N
for u in range(N):
    for v in range(u + 1, N):
        if can_add(u, v, adj): adj[u] |= 1 << v; adj[v] |= 1 << u
print("greedy", len(edges_of(adj))); write(adj, os.path.join(os.path.dirname(__file__), 'greedy.txt'))
