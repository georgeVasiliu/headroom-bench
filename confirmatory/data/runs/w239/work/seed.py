import sys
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
def torus_solve(W,H):
    N=W*H
    idx=lambda x,y:((y%H)*W+(x%W))
    placements=set()
    for o in O:
        for dx in range(W):
            for dy in range(H):
                cs=frozenset(idx(x+dx,y+dy) for x,y in o)
                if len(cs)==7: placements.add(cs)
    placements=[sorted(p) for p in placements]
    bycell=[[] for _ in range(N)]
    for pi,p in enumerate(placements):
        for c in p: bycell[c].append(pi)
    covered=[False]*N; sol=[]
    def rec():
        best=-1;bl=99
        for i in range(N):
            if not covered[i]:
                cnt=0
                for p in bycell[i]:
                    if not any(covered[j] for j in placements[p]):
                        cnt+=1
                        if cnt>=bl: break
                if cnt<bl:
                    bl=cnt;best=i
                    if cnt==0: break
        if best==-1: return True
        if bl==0: return False
        for p in bycell[best]:
            ii=placements[p]
            if any(covered[j] for j in ii): continue
            for j in ii: covered[j]=True
            sol.append(p)
            if rec(): return True
            sol.pop()
            for j in ii: covered[j]=False
        return False
    if rec(): return [placements[p] for p in sol],W,H
    return None,W,H
sol,W,H=torus_solve(14,7)
print("torus pieces",len(sol))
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
    assert found
    pieces.append(found)
N=47
best=None
for ox in range(14):
    for oy in range(7):
        out=[]
        for a in range(-2,6):
            for b in range(-2,9):
                for pc in pieces:
                    t=[(x+14*a+ox,y+7*b+oy) for x,y in pc]
                    if all(0<=x<N and 0<=y<N for x,y in t): out.append(t)
        if best is None or len(out)>best[0]: best=(len(out),ox,oy,out)
print("best periodic packing",best[:3])
with open('/work/seed.txt','w') as f:
    for t in best[3]: f.write(' '.join('%d %d'%(x,y) for x,y in t)+'\n')
print("uncovered:",N*N-7*best[0])
