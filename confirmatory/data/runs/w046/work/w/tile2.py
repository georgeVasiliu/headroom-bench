import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur))
    shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def solve(w,h,torus,nodecap=3000000):
    full=(1<<(w*h))-1
    pl=set()
    for s in shapes:
        sw=max(p[0] for p in s); sh=max(p[1] for p in s)
        for dx in range(w if torus else w-sw):
            for dy in range(h if torus else h-sh):
                m=0
                for (x,y) in s: m|=1<<(((dy+y)%h)*w+((dx+x)%w))
                if bin(m).count('1')!=7: continue
                pl.add(m)
    pl=sorted(pl)
    bycell=[[] for _ in range(w*h)]
    for m in pl:
        for i in range(w*h):
            if m>>i&1: bycell[i].append(m)
    res=[]
    nodes=[0]
    def rec(occ):
        nodes[0]+=1
        if nodes[0]>nodecap: raise TimeoutError
        if occ==full: return True
        i=0
        while occ>>i&1: i+=1
        for m in bycell[i]:
            if m&occ==0:
                res.append(m)
                if rec(occ|m): return True
                res.pop()
        return False
    try:
        ok=rec(0)
    except TimeoutError:
        return None
    return res if ok else []

tests=[(7,7),(7,14),(14,14),(7,21),(21,21),(14,21),(7,28),(28,28),(7,35),(7,42),(7,47),(14,7),(21,7)]
for (w,h) in tests:
    r=solve(w,h,True,2000000)
    print("TORUS",w,h, "TIMEOUT" if r is None else ("OK %d"%len(r) if r else "NO"), flush=True)
