import itertools, numpy as np
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return sorted(s)
O=orients()
N=47
def bound(px,py):
    n=px*py
    cons=[]
    for o in O:
        for dx in range(px):
            for dy in range(py):
                v=np.zeros(n)
                for x,y in o: v[((x+dx)%px)*py+((y+dy)%py)]+=1
                cons.append(v)
    A=np.array(cons)
    u,s,vt=np.linalg.svd(A)
    rank=int((s>1e-8).sum())
    ns=vt[rank:]
    bd=np.zeros(n)
    for x in range(N):
        for y in range(N): bd[(x%px)*py+(y%py)]+=1
    best=None;bestf=None
    if len(ns)>0:
        for trial in range(20000):
            coef=np.random.randn(len(ns))
            f=coef@ns
            M=np.abs(f).max()
            if M<1e-12: continue
            f=f/M
            S=abs(sum(bd[i]*f[i] for i in range(n)))
            if best is None or S>best: best=S;bestf=f
    return rank,n,best,bestf
for (px,py) in [(2,2),(2,3),(3,2),(3,3),(2,4),(4,2),(3,4),(4,3),(4,4),(2,5),(5,2),(3,5),(5,3),(4,5),(5,4),(5,5),(2,6),(6,2),(3,6),(6,3),(2,7),(7,2)]:
    r,n,b,f=bound(px,py)
    print(px,py,"rank",r,"n",n,"nullS",b, "UB", (2209-b)/7 if b else None)
