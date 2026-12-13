#!/usr/bin/env python3
import random, sys, time
from collections import deque

D = (7, 8, 9)
N = D[0]*D[1]*D[2]
def idx(x,y,z): return (x*D[1] + y)*D[2] + z
adj = [None]*N
coords = [None]*N
for x in range(D[0]):
    for y in range(D[1]):
        for z in range(D[2]):
            i = idx(x,y,z)
            coords[i] = (x,y,z)
            adj[i] = (idx((x+1)%D[0],y,z), idx((x-1)%D[0],y,z),
                      idx(x,(y+1)%D[1],z), idx(x,(y-1)%D[1],z),
                      idx(x,y,(z+1)%D[2]), idx(x,y,(z-1)%D[2]))

inpath = bytearray(N)
blocked = [0]*N

def load(p):
    for v in p: inpath[v] = 1
    for v in p:
        for u in adj[v]: blocked[u] += 1

def unload(p):
    for v in p: inpath[v] = 0
    for v in p:
        for u in adj[v]: blocked[u] = 0

def grow(P, rng, noise):
    while True:
        moved = False
        for side in (0,1):
            end = P[-1] if side==0 else P[0]
            cands = []
            bestc = 99
            for w in adj[end]:
                if inpath[w] or blocked[w] != 1: continue
                c = 0
                for u in adj[w]:
                    if not inpath[u] and blocked[u] == 0: c += 1
                if c < bestc: bestc = c; cands = [w]
                elif c == bestc: cands.append(w)
            if not cands: continue
            if noise and rng.random() < noise:
                # random valid candidate
                allc = [w for w in adj[end] if not inpath[w] and blocked[w]==1]
                w = allc[rng.randrange(len(allc))]
            else:
                w = cands[rng.randrange(len(cands))]
            if side==0: P.append(w)
            else: P.appendleft(w)
            inpath[w] = 1
            for u in adj[w]: blocked[u] += 1
            moved = True
        if not moved: return

def run(seed, tlimit, out, kmax=50, noise=0.0, restart=0.02, p1=0.15, kpow=1.0, verbose=True):
    rng = random.Random(seed)
    t0 = time.time()
    best = [0]; bestlen = 1; trials = 0
    while time.time()-t0 < tlimit*p1:
        s = [rng.randrange(N)]
        load(s); P = deque(s); grow(P, rng, noise); p = list(P); unload(p)
        trials += 1
        if len(p) > bestlen: bestlen = len(p); best = p
    cur = best
    while time.time()-t0 < tlimit:
        m = len(cur)
        km = min(m, kmax)
        if kpow == 1.0:
            k = rng.randrange(1, km+1)
        else:
            k = 1 + int(km * (rng.random()**kpow))
        side = rng.randrange(2)
        load(cur); P = deque(cur)
        if side==0:
            for _ in range(k):
                v = P.pop(); inpath[v]=0
                for u in adj[v]: blocked[u]-=1
        else:
            for _ in range(k):
                v = P.popleft(); inpath[v]=0
                for u in adj[v]: blocked[u]-=1
        grow(P, rng, noise); p = list(P); unload(p)
        trials += 1
        if len(p) >= len(cur):
            cur = p
            if len(p) > bestlen:
                bestlen = len(p); best = p
                with open(out,'w') as f:
                    for v in best: f.write("%d %d %d\n"%coords[v])
        elif rng.random() < restart:
            cur = best
    return bestlen, trials

if __name__ == '__main__':
    seed=int(sys.argv[1]); tl=float(sys.argv[2]); out=sys.argv[3]
    kw = eval(sys.argv[4]) if len(sys.argv)>4 else {}
    r = run(seed, tl, out, **kw)
    print("RESULT", r, kw)
