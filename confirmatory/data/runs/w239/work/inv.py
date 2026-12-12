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
for (px,py) in [(2,2),(2,3),(3,2),(3,3),(2,4),(4,2),(3,4),(4,3),(4,4),(1,4),(4,1),(1,7),(7,1),(2,7),(7,2)]:
    n=px*py
    bd=[0]*n
    for x in range(N):
        for y in range(N): bd[(x%px)*py+(y%py)]+=1
    A=np.zeros((len(O),n))
    for oi,o in enumerate(O):
        for x,y in o: A[oi,(x%px)*py+(y%py)]+=1
    # null space
    u,s,vt=np.linalg.svd(A)
    rank=int((s>1e-9).sum())
    ns=vt[rank:]
    best=None
    # search null space vectors: maximize |sum bd*f| / max|f|
    if len(ns)>0:
        for trial in range(3000):
            coef=np.random.randn(len(ns))
            f=coef@ns
            M=np.abs(f).max()
            if M<1e-9: continue
            f=f/M
            S=abs(sum(bd[i]*f[i] for i in range(n)))
            if best is None or S>best: best=S
    print(px,py,"rank",rank,"dim",n,"nullS",best)
