import sys,time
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
def placements(W,H):
    pls=set()
    for sh in orientations():
        mx=max(c[0] for c in sh); my=max(c[1] for c in sh)
        for dx in range(W-mx):
            for dy in range(H-my):
                pls.add(tuple(sorted((c[0]+dx,c[1]+dy) for c in sh)))
    return sorted(pls)
def solve(W,H,limit=1,deadline=None):
    pls=placements(W,H); n=W*H
    idx={(i%W,i//W):i for i in range(n)}
    pm=[]
    for cells in pls:
        m=0
        for c in cells: m|=1<<idx[c]
        pm.append(m)
    # index placements by cell
    bycell=[[] for _ in range(n)]
    for m in pm:
        mm=m
        while mm:
            low=mm&(-mm); i=low.bit_length()-1; bycell[i].append(m); mm^=low
    full=(1<<n)-1; sols=[]
    def rec(covered,chosen):
        if len(sols)>=limit: return
        if deadline and time.time()>deadline: raise TimeoutError
        if covered==full: sols.append(list(chosen)); return
        u=(~covered)&full
        # pick cell with fewest candidates
        best=None;bestc=None
        mm=u
        while mm:
            low=mm&(-mm); i=low.bit_length()-1; mm^=low
            c=[m for m in bycell[i] if not (m&covered)]
            if not c: return
            if bestc is None or len(c)<len(bestc):
                bestc=c
                if len(c)==1: break
        for m in bestc:
            chosen.append(m); rec(covered|m,chosen); chosen.pop()
            if len(sols)>=limit: return
    try:
        rec(0,[])
    except TimeoutError:
        return None,None
    return sols,pm

for W in range(2,16):
    for H in range(W,16):
        if (W*H)%7: continue
        t=time.time()
        s,_=solve(W,H,1,deadline=time.time()+5)
        print(W,H,"tileable" if s else ("no" if s==[] else "timeout"), round(time.time()-t,2), flush=True)
