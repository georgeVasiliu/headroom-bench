import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    s=set()
    cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        for refl in (False,True):
            q=[(-x,y) if refl else (x,y) for x,y in cur]
            mx=min(c[0] for c in q); my=min(c[1] for c in q)
            s.add(tuple(sorted((x-mx,y-my) for x,y in q)))
    return s
S=orients()
print("orientations:",len(S))
def solve(W,H,holes=0):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    pls=[]
    for sh in S:
        w=max(c[0] for c in sh); h=max(c[1] for c in sh)
        for ox in range(W-w):
            for oy in range(H-h):
                cells2=[idx[(x+ox,y+oy)] for x,y in sh]
                pls.append(cells2)
    # dedupe
    pls=list({tuple(sorted(p)) for p in pls})
    n=len(cells)
    cover=[[] for _ in range(n)]
    for i,p in enumerate(pls):
        for c in p: cover[c].append(i)
    used=[False]*n
    res=[]
    nodes=[0]
    def rec(depth,h):
        nodes[0]+=1
        if nodes[0]>3000000: raise RuntimeError
        # min degree
        best=None;bc=None
        for c in range(n):
            if used[c]: continue
            cnt=0
            for p in cover[c]:
                if not any(used[x] for x in pls[p]): cnt+=1
            if bc is None or cnt<bc: bc=cnt;best=c
            if cnt==0: break
        if best is None:
            return True
        for p in cover[best]:
            if any(used[x] for x in pls[p]): continue
            for x in pls[p]: used[x]=True
            res.append(p)
            if rec(depth+1,h): return True
            res.pop()
            for x in pls[p]: used[x]=False
        if h<holes:
            used[best]=True
            res.append(('H',best))
            if rec(depth+1,h+1): return True
            res.pop(); used[best]=False
        return False
    try:
        ok=rec(0,0)
    except RuntimeError:
        return None,None
    return ok,res
for (W,H) in [(4,7),(7,7),(7,14),(5,7),(3,7)]:
    ok,res=solve(W,H,0)
    print(W,H,ok,len(res) if res else None)
