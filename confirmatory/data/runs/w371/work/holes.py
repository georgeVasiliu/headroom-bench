import sys,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
O=orients()
def solve(W,H=None,maxholes=4,nodelimit=3000000):
    if H is None: H=W
    N=W*H
    pls=set()
    for o in O:
        mw=max(x for x,y in o); mh=max(y for x,y in o)
        for dx in range(W-mw):
            for dy in range(H-mh):
                pls.add(tuple(sorted((x+dx)*H+(y+dy) for x,y in o)))
    pl=[list(p) for p in pls]
    bycell=[[] for _ in range(N)]
    for i,p in enumerate(pl):
        for c in p: bycell[c].append(i)
    covered=[False]*N
    holes=[];sol=[]
    nodes=[0]
    def rec(U, holesleft, sol):
        # U = number of uncovered cells
        if U==0:
            return True
        if U<holesleft: return False
        if (U-holesleft)%7: return False
        nodes[0]+=1
        if nodes[0]>nodelimit: raise TimeoutError
        # choose uncovered cell with fewest placements
        best=None;bl=10**9
        for c in range(N):
            if covered[c]: continue
            l=0
            for i in bycell[c]:
                p=pl[i]
                if not any(covered[x] for x in p): l+=1
            if l<bl:
                bl=l;best=c
                if bl==0: break
        if bl==0:
            if holesleft==0: return False
            covered[best]=True; holes.append(best)
            ok=rec(U-1,holesleft-1,sol)
            if ok: return True
            holes.pop(); covered[best]=False
            return False
        for i in bycell[best]:
            p=pl[i]
            if any(covered[x] for x in p): continue
            for x in p: covered[x]=True
            sol.append(p)
            if rec(U-7,holesleft,sol): return True
            sol.pop()
            for x in p: covered[x]=False
        if holesleft>0:
            covered[best]=True; holes.append(best)
            ok=rec(U-1,holesleft-1,sol)
            if ok: return True
            holes.pop(); covered[best]=False
        return False
    try:
        ok=rec(N,maxholes,sol)
    except TimeoutError:
        return None,nodes[0],[]
    return ok,nodes[0],holes[:]
for W in [9,12,16]:
    t=time.time()
    ok,n,h=solve(W)
    print(W,ok,n,'holes',[(c//W,c%W) for c in h],round(time.time()-t,2)); sys.stdout.flush()
