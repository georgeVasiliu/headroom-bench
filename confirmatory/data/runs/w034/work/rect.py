import sys,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def rots(c):
    out=set(); cur=list(c)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        out.add(norm(cur)); out.add(norm([(-x,y) for x,y in cur]))
    return out
sh=sorted(rots(P))
def solve(W,H,timeout=10):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    cands=[]
    for s in sh:
        w=max(x for x,y in s)+1; h=max(y for x,y in s)+1
        for oy in range(H-h+1):
            for ox in range(W-w+1):
                m=0
                for x,y in s: m|=1<<idx[(x+ox,y+oy)]
                cands.append(m)
    full=(1<<(W*H))-1
    # cell to candidate indices
    bycell=[[] for _ in range(W*H)]
    for i,m in enumerate(cands):
        mm=m
        while mm:
            b=mm&-mm; j=b.bit_length()-1; bycell[j].append(i); mm-=b
    # DLX-ish recursive with bitmask, choose uncovered cell with fewest available
    t0=time.time()
    sol=[]
    def rec(covered):
        if time.time()-t0>timeout: raise TimeoutError
        if covered==full: return True
        # choose cell with min candidates compatible
        best=None;bestlist=None
        unc=full^covered
        mm=unc
        while mm:
            b=mm&-mm; j=b.bit_length()-1; mm-=b
            lst=[i for i in bycell[j] if cands[i]&covered==0]
            if not lst: return False
            if best is None or len(lst)<len(bestlist):
                best=j;bestlist=lst
                if len(lst)==1: break
        # try
        # sort by maybe
        for i in bestlist:
            sol.append(i)
            if rec(covered|cands[i]): return True
            sol.pop()
        return False
    try:
        ok=rec(0)
    except TimeoutError:
        return None
    if ok:
        return [cands[i] for i in sol]
    return False
for W,H in [(7,4),(7,7),(7,8),(7,12),(14,4),(14,7),(21,4),(28,4),(5,7),(47,47),(42,47),(47,42)]:
    r=solve(W,H,timeout=5)
    print(W,H, 'timeout' if r is None else ('yes' if r else 'no'), len(r) if isinstance(r,list) else '')
