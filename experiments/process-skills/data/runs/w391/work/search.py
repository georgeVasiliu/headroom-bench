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
    for v in p:
        inpath[v] = 1
    for v in p:
        for u in adj[v]:
            blocked[u] += 1

def unload(p):
    for v in p:
        inpath[v] = 0
    for v in p:
        for u in adj[v]:
            blocked[u] = 0

def grow(P, rng):
    while True:
        moved = False
        for side in (0,1):
            end = P[-1] if side==0 else P[0]
            cands = []
            bestc = 99
            for w in adj[end]:
                if inpath[w] or blocked[w] != 1:
                    continue
                c = 0
                for u in adj[w]:
                    if not inpath[u] and blocked[u] == 0:
                        c += 1
                if c < bestc:
                    bestc = c; cands = [w]
                elif c == bestc:
                    cands.append(w)
            if not cands:
                continue
            w = cands[rng.randrange(len(cands))]
            if side==0:
                P.append(w)
            else:
                P.appendleft(w)
            inpath[w] = 1
            for u in adj[w]:
                blocked[u] += 1
            moved = True
        if not moved:
            return

def main():
    seed = int(sys.argv[1]) if len(sys.argv)>1 else 0
    tlimit = float(sys.argv[2]) if len(sys.argv)>2 else 60.0
    out = sys.argv[3] if len(sys.argv)>3 else 'best.txt'
    rng = random.Random(seed)
    t0 = time.time()
    best = [0]
    bestlen = 1
    trials = 0
    while time.time()-t0 < tlimit*0.15:
        s = [rng.randrange(N)]
        load(s)
        P = deque(s)
        grow(P, rng)
        p = list(P)
        unload(p)
        trials += 1
        if len(p) > bestlen:
            bestlen = len(p); best = p
    print("phase1 trials", trials, "best", bestlen, flush=True)
    cur = best
    while time.time()-t0 < tlimit:
        m = len(cur)
        k = rng.randrange(1, min(m, 50)+1)
        side = rng.randrange(2)
        load(cur)
        P = deque(cur)
        if side==0:
            for _ in range(k):
                v = P.pop()
                inpath[v]=0
                for u in adj[v]:
                    blocked[u]-=1
        else:
            for _ in range(k):
                v = P.popleft()
                inpath[v]=0
                for u in adj[v]:
                    blocked[u]-=1
        grow(P, rng)
        p = list(P)
        unload(p)
        trials += 1
        if len(p) >= len(cur):
            cur = p
            if len(p) > bestlen:
                bestlen = len(p); best = p
                with open(out,'w') as f:
                    for v in best:
                        f.write("%d %d %d\n"%coords[v])
                print("best", bestlen, "t=%.1f"%(time.time()-t0), flush=True)
        elif rng.random() < 0.02:
            cur = best
    print("final", bestlen, "trials", trials)

main()
