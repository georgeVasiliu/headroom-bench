import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print(len(shapes),"orientations")
def solve(W,H,tl):
    import time
    t0=time.time()
    # placements
    bycell={}
    for s in shapes:
        w=max(p[0] for p in s)+1; h=max(p[1] for p in s)+1
        for ox in range(W-w+1):
            for oy in range(H-h+1):
                m=0
                for x,y in s: m|=1<<((oy+y)*W+ox+x)
                first=None
                for x,y in s:
                    i=(oy+y)*W+ox+x
                    if first is None or i<first: first=i
                bycell.setdefault(first,[]).append(m)
    full=(1<<(W*H))-1
    sol=[]
    def rec(covered):
        if time.time()-t0>tl: raise TimeoutError
        if covered==full: return True
        # first uncovered
        inv=(~covered)&full
        i=(inv&-inv).bit_length()-1
        for m in bycell.get(i,()):
            if m&covered: continue
            sol.append(m)
            if rec(covered|m): return True
            sol.pop()
        return False
    try:
        ok=rec(0)
    except TimeoutError:
        return None
    return sol if ok else False
for (W,H) in [(7,2),(7,3),(7,4),(7,5),(7,6),(7,7),(4,7),(6,7),(7,8),(7,9),(7,10),(2,7),(3,7),(14,7),(14,14),(4,14),(6,14),(8,7),(9,7),(5,7)]:
    r=solve(W,H,8)
    print(W,H,"->",("TILE" if r else ("timeout" if r is None else "no")))
    sys.stdout.flush()
