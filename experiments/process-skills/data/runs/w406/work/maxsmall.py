import sys
sys.setrecursionlimit(100000)
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def maxpack(W,H,timeout_nodes=20_000_000):
    N=W*H
    pl=set()
    for s in shapes:
        mw=max(a for a,b in s); mh=max(b for a,b in s)
        for dx in range(W-mw):
            for dy in range(H-mh):
                m=0
                for a,b in s: m|=1<<((b+dy)*W+a+dx)
                pl.add(m)
    pl=sorted(pl)
    bycell=[[] for _ in range(N)]
    for m in pl:
        mm=m
        while mm:
            lb=mm&-mm; i=lb.bit_length()-1; mm^=lb
            bycell[i].append(m)
    full=(1<<N)-1
    best=0
    nodes=0
    import time
    t0=time.time()
    def rec(occ,cnt):
        nonlocal best,nodes
        nodes+=1
        if nodes>timeout_nodes or time.time()-t0>30: raise TimeoutError
        if cnt>best: best=cnt
        free=(~occ)&full
        nfree=bin(free).count('1')
        if cnt+nfree//7<=best: return
        # choose free cell with fewest placements
        mm=free; bc=-1; bv=99
        while mm:
            lb=mm&-mm; i=lb.bit_length()-1; mm^=lb
            c=0
            for m in bycell[i]:
                if m&occ==0: c+=1
            if c<bv: bv=c; bc=i
            if c==0: break
        if bc<0: return
        opts=[m for m in bycell[bc] if m&occ==0]
        for m in opts:
            rec(occ|m,cnt+1)
        # also allow leaving bc uncovered
        rec(occ|(1<<bc),cnt)
    try:
        rec(0,0)
        return best,nodes,False
    except TimeoutError:
        return best,nodes,True

for W,H in [(5,5),(5,6),(6,6),(6,7),(7,7),(7,8),(8,8),(9,9),(10,10),(7,14),(11,11),(12,12)]:
    b,n,to=maxpack(W,H)
    print(W,H,"max",b,"of",(W*H)//7,"nodes",n,"timeout",to, "density %.3f"%(b*7/(W*H)),flush=True)
