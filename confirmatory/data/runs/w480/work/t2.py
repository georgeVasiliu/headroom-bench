P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tsolve(w,h,count_only=False,maxnodes=10**7):
    cells=w*h
    if cells%7: return None
    full=(1<<cells)-1
    cov=[[] for _ in range(cells)]
    seen=set()
    for s in shapes:
        for oy in range(h):
            for ox in range(w):
                m=0
                for (x,y) in s: m|=1<<((y+oy)%h*w+(x+ox)%w)
                if m in seen: continue
                seen.add(m)
                for i in range(cells):
                    if m>>i&1: cov[i].append(m)
    nodes=[0]; sol=[]
    def rec(used):
        nodes[0]+=1
        if nodes[0]>maxnodes: raise RuntimeError
        if used==full: return True
        free=~used&full; i=(free&-free).bit_length()-1
        for m in cov[i]:
            if m&used==0:
                sol.append(m)
                if rec(used|m): return True
                sol.pop()
        return False
    try:
        ok=rec(0)
    except RuntimeError:
        return "LIMIT"
    return sol if ok else None
for w,h in [(5,7),(5,14),(5,21),(5,28),(6,7),(7,7),(7,21),(9,7),(10,7),(11,7),(12,7),(13,7),(47,7),(6,14),(8,7)]:
    if (w*h)%7: print(w,h,"skip"); continue
    r=tsolve(w,h)
    print(w,h, ("OK %d"%len(r)) if isinstance(r,list) else r, flush=True)
