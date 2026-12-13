import sys, random
sys.setrecursionlimit(100000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return sorted(s)
O=orients()
def torus_solve(W,H,seed=0,nodecap=3000000):
    rnd=random.Random(seed)
    N=W*H
    idx=lambda x,y:((y%H)*W+(x%W))
    placements=set()
    for o in O:
        for dx in range(W):
            for dy in range(H):
                cs=frozenset(idx(x+dx,y+dy) for x,y in o)
                if len(cs)==7: placements.add(cs)
    placements=[sorted(p) for p in placements]
    rnd.shuffle(placements)
    bycell=[[] for _ in range(N)]
    for pi,p in enumerate(placements):
        for c in p: bycell[c].append(pi)
    covered=[False]*N; sol=[]; cnt=[0]
    def rec():
        cnt[0]+=1
        if cnt[0]>nodecap: raise TimeoutError
        best=-1;bl=99
        for i in range(N):
            if not covered[i]:
                c2=0
                for p in bycell[i]:
                    if not any(covered[j] for j in placements[p]):
                        c2+=1
                        if c2>=bl: break
                if c2<bl:
                    bl=c2;best=i
                    if c2==0: break
        if best==-1: return True
        if bl==0: return False
        rows=bycell[best][:]
        rnd.shuffle(rows)
        for p in rows:
            ii=placements[p]
            if any(covered[j] for j in ii): continue
            for j in ii: covered[j]=True
            sol.append(p)
            if rec(): return True
            sol.pop()
            for j in ii: covered[j]=False
        return False
    try:
        if rec(): return [placements[p] for p in sol],W,H
    except TimeoutError: pass
    return None,W,H
def pieces_from_tiling(sol,W,H):
    pieces=[]
    for p in sol:
        cs=set((i%W,i//W) for i in p)
        found=None
        for o in O:
            for dx in range(W):
                for dy in range(H):
                    if set(((x+dx)%W,(y+dy)%H) for x,y in o)==cs:
                        found=[(x+dx,y+dy) for x,y in o];break
                if found:break
            if found:break
        if found is None: return None
        pieces.append(found)
    return pieces
N=47
best=(0,None,None)
for (a,b) in [(14,7),(7,14),(21,7),(28,7),(14,14),(21,14),(14,21),(7,21),(35,7),(42,7),(28,14),(21,21),(12,7),(7,12),(9,7),(7,9),(16,7),(18,7),(7,18),(15,7),(7,15),(10,7),(7,10),(11,7),(13,7)]:
    for sd in range(3):
        r,W,H=torus_solve(a,b,seed=sd*97+1)
        if r is None: continue
        pcs=pieces_from_tiling(r,a,b)
        if pcs is None: continue
        for ox in range(a):
            for oy in range(b):
                out=[]
                for i in range(-3,N//a+4):
                    for j in range(-3,N//b+4):
                        for pc in pcs:
                            t=[(x+a*i+ox,y+b*j+oy) for x,y in pc]
                            if all(0<=x<N and 0<=y<N for x,y in t): out.append(t)
                if len(out)>best[0]: best=(len(out),(a,b,ox,oy),out)
    print(a,b,"best so far",best[0],best[1],flush=True)
print("BEST",best[0],best[1])
with open('/work/seed2.txt','w') as f:
    for t in best[2]: f.write(' '.join('%d %d'%(x,y) for x,y in t)+'\n')
