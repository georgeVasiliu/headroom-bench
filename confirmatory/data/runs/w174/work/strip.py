import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    s=set();cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        for refl in (False,True):
            q=[(-x,y) if refl else (x,y) for x,y in cur]
            mx=min(c[0] for c in q);my=min(c[1] for c in q)
            s.add(tuple(sorted((x-mx,y-my) for x,y in q)))
    return [list(t) for t in s]
S=orients()
def strip(w,limit=2000000):
    # state=(r0,r1,r2) bitmask rows
    from collections import deque
    # precompute placements: (orientation, cell index) with topmost row 0, anchor at cell (x,0)
    pls=[]
    for sh in S:
        h=max(c[1] for c in sh)
        for i,(ax,ay) in enumerate(sh):
            if ay!=0: continue
            # place so that cell i is at (x,0): offset=(-ax,0)
            cells=[(c[0]-ax,c[1]) for c in sh]
            if min(c[0] for c in cells)<0: continue
            if max(c[0] for c in cells)>=w: continue
            pls.append(cells)
    seen={}; dq=deque([(0,0,0)]); seen[(0,0,0)]=0
    found=None
    while dq:
        st=dq.popleft(); d=seen[st]
        if d>200: break
        res=set()
        r0,r1,r2=st
        def rec(a,b,c,dd,x):
            while x<w and (a>>x)&1: x+=1
            if x==w:
                res.add((b,c,dd)); return
            for cells in pls:
                ok=True; m=[a,b,c,dd]
                for (cx,cy) in cells:
                    X=cx+x; Y=cy
                    if Y>3: ok=False;break
                    if (m[Y]>>X)&1: ok=False;break
                if not ok: continue
                m2=[a,b,c,dd]
                for (cx,cy) in cells: m2[cy]|=1<<(cx+x)
                rec(m2[0],m2[1],m2[2],m2[3],x+1)
        rec(r0,r1,r2,0,0)
        for ns in res:
            if ns==(0,0,0): found=d+1; break
            if ns not in seen:
                seen[ns]=d+1; dq.append(ns)
        if found: break
    return found,len(seen)
for w in range(3,13):
    f,n=strip(w)
    print("w=%d"%w, "TILABLE period=%s"%f if f else "no", "states=%d"%n, flush=True)
