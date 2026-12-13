import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return list(s)
O=orients()
print("num orients",len(O))
def tile(W,H):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=len(cells)
    placements=[]
    bycell=[[] for _ in range(N)]
    for o in O:
        for dx in range(-3,W+1):
            for dy in range(-4,H+1):
                cs=[(x+dx,y+dy) for x,y in o]
                if all(0<=x<W and 0<=y<H for x,y in cs):
                    ii=[idx[c] for c in cs]
                    pi=len(placements); placements.append(ii)
                    for j in ii: bycell[j].append(pi)
    # exact cover with DLX-ish simple
    sys.setrecursionlimit(10000)
    covered=[False]*N
    used=[False]*len(placements)
    sol=[]
    # choose uncovered cell with fewest available placements
    def rec():
        # find best cell
        best=-1;bl=99
        for i in range(N):
            if not covered[i]:
                cnt=0
                for p in bycell[i]:
                    if all(not covered[j] for j in placements[p]): cnt+=1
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
    if rec(): return [placements[p] for p in sol],cells
    return None,cells
for (W,H) in [(7,4),(7,7),(7,10),(7,13),(14,4),(14,7),(4,7),(5,7),(7,2),(7,1),(14,2),(21,2),(21,4)]:
    r,_=tile(W,H)
    print(W,H,"OK" if r else "no")
    if r and W*H<=49:
        for ii in r:
            print(sorted(ii))
