import cmath, itertools
base=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    res=set()
    cur=list(base)
    for r in range(4):
        cur=[(y,-x) for (x,y) in cur]
        for f in (0,1):
            pts=[(-x,y) for (x,y) in cur] if f else cur[:]
            mx=min(p[0] for p in pts); my=min(p[1] for p in pts)
            res.add(tuple(sorted((p[0]-mx,p[1]-my) for p in pts)))
    return [list(o) for o in res]
O=orients()
print("orientations",len(O))
for p in range(2,13):
    zeta=cmath.exp(2j*cmath.pi/p)
    found=[]
    for a in range(p):
        for b in range(p):
            if a==0 and b==0: continue
            sums=[sum(zeta**((a*x+b*y)%p) for (x,y) in o) for o in O]
            if all(abs(s)<1e-9 for s in sums):
                found.append((a,b))
    if found: print("p=",p,"characters:",found)
