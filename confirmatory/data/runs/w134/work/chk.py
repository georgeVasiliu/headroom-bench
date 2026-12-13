import itertools, cmath
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print(len(shapes))
def tilings(W,H,limit=1):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=W*H
    pls=[]
    for s in shapes:
        mw=max(a for a,b in s); mh=max(b for a,b in s)
        for dx in range(W-mw):
            for dy in range(H-mh):
                mask=0
                for a,b in s: mask|=1<<idx[(a+dx,b+dy)]
                pls.append(mask)
    full=(1<<N)-1
    res=[]
    def dfs(used,acc):
        if used==full:
            res.append(list(acc)); return len(res)>=limit
        # first empty
        i=0
        while used>>i&1: i+=1
        for p in pls:
            if p>>i&1 and not (p&used):
                acc.append(p)
                if dfs(used|p,acc): return True
                acc.pop()
        return False
    dfs(0,[])
    return res
print("3x7:",len(tilings(3,7,10)))
print("7x7:",len(tilings(7,7,5)))
# Fourier zeros
import math
m=12
def S(s,a,b):
    return sum(cmath.exp(2j*math.pi*(a*x+b*y)/m) for x,y in s)
zeros=[]
for a in range(m):
    for b in range(m):
        if a==0 and b==0: continue
        vals=[S(s,a,b) for s in shapes]
        if all(abs(v)<1e-9 for v in vals): zeros.append((a,b))
print("freq with all S=0 (m=12):",zeros)
