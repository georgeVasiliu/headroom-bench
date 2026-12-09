import cmath
base=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    res=set(); cur=list(base)
    for r in range(4):
        cur=[(y,-x) for (x,y) in cur]
        for f in (0,1):
            pts=[(-x,y) for (x,y) in cur] if f else cur[:]
            mx=min(p[0] for p in pts); my=min(p[1] for p in pts)
            res.add(tuple(sorted((p[0]-mx,p[1]-my) for p in pts)))
    return [list(o) for o in res]
O=orients()
good=[]
M=40
for p in range(1,M+1):
    for q in range(1,M+1):
        for a in range(p):
            for b in range(q):
                if a==0 and b==0: continue
                ok=True
                for o in O:
                    s=sum(cmath.exp(2j*cmath.pi*(a*x/p+b*y/q)) for (x,y) in o)
                    if abs(s)>1e-9: ok=False;break
                if ok: good.append((p,q,a,b))
print(len(good))
for g in good[:50]: print(g)
