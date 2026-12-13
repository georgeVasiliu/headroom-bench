import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(s):
    mx=min(c[0] for c in s); my=min(c[1] for c in s)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in s))
cur=list(P); S=set()
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for (x,y) in cur]))
SH=[list(s) for s in S]
def tilable(W,H):
    if (W*H)%7: return None
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    n=W*H
    plist=[]
    for s in SH:
        w=max(c[0] for c in s); h=max(c[1] for c in s)
        for dx in range(W-w):
            for dy in range(H-h):
                m=0
                for c in s: m|=1<<idx[(c[0]+dx,c[1]+dy)]
                plist.append(m)
    plist=sorted(set(plist))
    bycell=[[] for _ in range(n)]
    for m in plist:
        for i in range(n):
            if m>>i&1: bycell[i].append(m)
    board=[0]
    sol=[]
    def rec(occ):
        if occ==(1<<n)-1: return True
        # min options cell
        best=None;bl=1e9
        for i in range(n):
            if not (occ>>i&1):
                c=sum(1 for m in bycell[i] if not (m&occ))
                if c<bl: bl=c;best=i
                if c==0: return False
        for m in bycell[best]:
            if not (m&occ):
                sol.append(m)
                if rec(occ|m): return True
                sol.pop()
        return False
    ok=rec(0)
    return sol if ok else None
import time
t0=time.time()
for W in range(2,17):
    for H in range(2,17):
        if (W*H)%7: continue
        r=tilable(W,H)
        print(W,H,'OK' if r else 'no', flush=True)
    if time.time()-t0>40: break
