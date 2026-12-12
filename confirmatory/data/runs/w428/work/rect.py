import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cs):
    mx=min(c[0] for c in cs); my=min(c[1] for c in cs)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cs))
sh=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for (x,y) in cur]))
sh=sorted(sh)
def tile(W,H,nodes=[0]):
    full=W*H
    pls=[]
    for s in sh:
        mx=max(c[0] for c in s); my=max(c[1] for c in s)
        for tx in range(W-mx):
            for ty in range(H-my):
                m=0
                for a,b in s: m|=1<<((tx+a)*H+(ty+b))
                pls.append(m)
    bycell=[[] for _ in range(full)]
    for i,m in enumerate(pls):
        mm=m
        while mm:
            b=(mm&-mm).bit_length()-1; mm&=mm-1
            bycell[b].append(i)
    # order cells by list length
    order=sorted(range(full),key=lambda c:len(bycell[c]))
    def rec(cov):
        nodes[0]+=1
        if cov==(1<<full)-1: return []
        # pick uncovered cell with fewest available
        best=None;bo=None
        for c in order:
            if cov>>c&1: continue
            opts=[i for i in bycell[c] if not (pls[i]&cov)]
            if bo is None or len(opts)<len(bo):
                bo=opts;best=c
                if not opts: return None
        for i in bo:
            r=rec(cov|pls[i])
            if r is not None: return [i]+r
        return None
    return rec(0),nodes[0]
import time
res=[]
for W in range(3,22):
    for H in range(W,22):
        if (W*H)%7: continue
        if W*H>260: continue
        nodes=[0]
        t=time.time()
        r,n=tile(W,H,nodes)
        if r is not None: print("TILE",W,H,W*H//7,"nodes",n,"%.2fs"%(time.time()-t),flush=True)
