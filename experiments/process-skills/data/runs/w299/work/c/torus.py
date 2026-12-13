import sys,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def torus(W,H,tl):
    t0=time.time()
    N=W*H
    pls=set()
    for s in shapes:
        for ox in range(W):
            for oy in range(H):
                cells=set(((ox+x)%W,(oy+y)%H) for x,y in s)
                if len(cells)!=7: continue
                m=0
                for (x,y) in cells: m|=1<<(y*W+x)
                pls.add(m)
    pls=sorted(pls,key=lambda m:-m.bit_count())
    bycell={}
    for m in pls:
        i=(m&-m).bit_length()-1
        bycell.setdefault(i,[]).append(m)
    full=(1<<N)-1
    sol=[]
    def rec(cov):
        if time.time()-t0>tl: raise TimeoutError
        if cov==full: return True
        inv=(~cov)&full
        i=(inv&-inv).bit_length()-1
        for m in bycell.get(i,()):
            if m&cov: continue
            if rec(cov|m):
                sol.append(m); return True
        return False
    try:
        ok=rec(0)
    except TimeoutError:
        return None,None
    return ok,sol
res=[]
for W in range(3,26):
    for H in range(3,W+1):
        if (W*H)%7: continue
        ok,sol=torus(W,H,3)
        if ok:
            print("TORUS TILES",W,H)
            res.append((W,H,len(sol)))
            sys.stdout.flush()
        elif ok is None:
            print("timeout",W,H)
            sys.stdout.flush()
print("done",res)
