import sys
sys.setrecursionlimit(10000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur))
    shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print(len(shapes))
def solve(w,h,limit=1):
    N=w*h
    assert N%7==0
    full=(1<<N)-1
    # precompute placements as bitmasks
    pl=[]
    for s in shapes:
        for dx in range(w):
            for dy in range(h):
                m=0
                ok=True
                for (a,b) in s:
                    x=(a+dx)%w; y=(b+dy)%h
                    m|=1<<(y*w+x)
                if bin(m).count('1')!=7: ok=False
                if ok: pl.append(m)
    pl=list(set(pl))
    sols=[]
    def dfs(cov,depth,sol):
        if len(sols)>=limit: return
        if cov==full:
            sols.append(list(sol)); return
        # first empty
        i=0
        while cov>>i&1: i+=1
        for m in pl:
            if m>>i&1 and m&cov==0:
                sol.append(m); dfs(cov|m,depth+1,sol); sol.pop()
                if len(sols)>=limit: return
    dfs(0,0,[])
    return sols
import itertools
for (w,h) in [(7,4),(4,7),(7,7),(7,8),(8,7),(7,5),(5,7),(7,6),(6,7),(7,9),(9,7),(14,7),(7,14),(7,2),(2,7),(7,1),(1,7),(7,3),(3,7),(7,10),(10,7),(7,11),(11,7),(7,12),(12,7),(7,13),(13,7)]:
    if (w*h)%7: continue
    s=solve(w,h,1)
    print(w,h,'TILING' if s else 'no')
