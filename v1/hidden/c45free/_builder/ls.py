# plain random-restart local search: random maximal graph; then remove k random
# edges and refill greedily over all non-edges in random order; accept if not worse.
import sys, os, time, random
sys.path.insert(0, os.path.dirname(__file__))
from common import *
seed = int(sys.argv[1]); T = float(sys.argv[2]) if len(sys.argv) > 2 else 240
random.seed(seed); t0 = time.process_time()
pairs = [(u, v) for u in range(N) for v in range(u + 1, N)]
def fill(adj):
    p = pairs[:]; random.shuffle(p)
    for u, v in p:
        if can_add(u, v, adj): adj[u] |= 1 << v; adj[v] |= 1 << u
def ne(adj): return sum(bin(x).count('1') for x in adj) // 2
best = None; bs = 0; rep30 = None
while time.process_time() - t0 < T:
    adj = [0] * N; fill(adj); cur = ne(adj); stall = 0
    while stall < 60 and time.process_time() - t0 < T:
        a2 = adj[:]
        E = edges_of(a2)
        for u, v in random.sample(E, random.randint(1, 5)):
            a2[u] &= ~(1 << v); a2[v] &= ~(1 << u)
        fill(a2); c2 = ne(a2)
        if c2 >= cur:
            stall = 0 if c2 > cur else stall + 1
            adj, cur = a2, c2
        else: stall += 1
        if cur > bs: bs = cur; best = adj[:]
        if rep30 is None and time.process_time() - t0 >= 30:
            rep30 = bs; print("seed", seed, "t=30", rep30, flush=True)
print("seed", seed, "t=%g" % T, bs, flush=True)
write(best, os.path.join(os.path.dirname(__file__), 'ls_seed%d.txt' % seed))
