import time
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
def orientations():
    s=set(); cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
ORS=orientations()
def solve_torus(W,H,deadline):
    n=W*H
    pls=set()
    for sh in ORS:
        for dx in range(W):
            for dy in range(H):
                cells=frozenset(((c[0]+dx)%W,(c[1]+dy)%H) for c in sh)
                if len(cells)==7: pls.add(cells)
    idx={(i%W,i//W):i for i in range(n)}
    pm=[]
    for cells in pls:
        m=0
        for c in cells: m|=1<<idx[c]
        pm.append(m)
    bycell=[[] for _ in range(n)]
    for m in pm:
        mm=m
        while mm:
            low=mm&(-mm); i=low.bit_length()-1; bycell[i].append(m); mm^=low
    full=(1<<n)-1
    found=[None]
    def rec(covered,chosen):
        if found[0]: return
        if time.time()>deadline: raise TimeoutError
        if covered==full: found[0]=list(chosen); return
        u=(~covered)&full; bestc=None; mm=u
        while mm:
            low=mm&(-mm); i=low.bit_length()-1; mm^=low
            c=[m for m in bycell[i] if not (m&covered)]
            if not c: return
            if bestc is None or len(c)<len(bestc):
                bestc=c
                if len(c)==1: break
        for m in bestc:
            chosen.append(m); rec(covered|m,chosen); chosen.pop()
            if found[0]: return
    try: rec(0,[])
    except TimeoutError: return "timeout",None
    return ("tile" if found[0] else "no"),found[0]
for W in range(3,22):
    for H in range(W,22):
        if (W*H)%7: continue
        t=time.time()
        r,sol=solve_torus(W,H,t+3)
        print(W,H,r,round(time.time()-t,2),flush=True)
