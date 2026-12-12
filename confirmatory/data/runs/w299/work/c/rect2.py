import sys,time
def shapes_of(P):
    def norm(c):
        mx=min(p[0] for p in c); my=min(p[1] for p in c)
        return tuple(sorted((x-mx,y-my) for x,y in c))
    shapes=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
    return sorted(shapes)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
SH=shapes_of(P)
def solve(W,H,tl,shapes):
    t0=time.time()
    bycell={}
    for s in shapes:
        w=max(p[0] for p in s)+1; h=max(p[1] for p in s)+1
        for ox in range(W-w+1):
            for oy in range(H-h+1):
                m=0; first=10**9
                for x,y in s:
                    i=(oy+y)*W+ox+x
                    m|=1<<i
                    if i<first: first=i
                bycell.setdefault(first,[]).append(m)
    full=(1<<(W*H))-1
    nodes=[0]
    def rec(covered):
        nodes[0]+=1
        if time.time()-t0>tl: raise TimeoutError
        if covered==full: return True
        inv=(~covered)&full
        i=(inv&-inv).bit_length()-1
        for m in bycell.get(i,()):
            if m&covered: continue
            if rec(covered|m): return True
        return False
    try:
        ok=rec(0)
    except TimeoutError:
        return None,nodes[0]
    return ok,nodes[0]
# validate with L tromino
L=[(0,0),(1,0),(0,1)]
print("L tromino 2x3:",solve(2,3,2,shapes_of(L)))
print("L tromino 3x3:",solve(3,3,2,shapes_of(L)))
for (W,H) in [(3,7),(4,7),(6,7),(7,7),(9,7),(12,7),(14,7),(14,14),(21,14),(21,21),(12,12),(10,7)]:
    r,n=solve(W,H,5,SH)
    print(W,H,"->",r,"nodes",n)
    sys.stdout.flush()
