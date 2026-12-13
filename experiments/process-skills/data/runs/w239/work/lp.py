import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return list(s)
O=orients()
def cnts(o,mx,my):
    v=[0]*(mx*my)
    for x,y in o: v[(x%mx)*my+(y%my)]+=1
    return v
def lpbound(mx,my):
    # variables w[0..mx*my-1], maximize sum over board cells of w
    # board counts
    n=mx*my
    bd=[0]*n
    for x in range(47):
        for y in range(47):
            bd[(x%mx)*my+(y%my)]+=1
    A=[cnts(o,mx,my) for o in O]
    best=None
    # enumerate vertices: choose n active constraints from A(<=1) and w>=0
    cons=[(a,1.0) for a in A]+[([1 if j==i else 0 for j in range(n)],0.0) for i in range(n)]
    import numpy as np
    cons=[(list(map(float,a)),b) for a,b in cons]
    for comb in itertools.combinations(range(len(cons)),n):
        M=np.array([cons[i][0] for i in comb]); rhs=np.array([cons[i][1] for i in comb])
        try:
            w=np.linalg.solve(M,rhs)
        except Exception:
            continue
        if min(w)<-1e-9: continue
        ok=all(sum(a[i]*w[i] for i in range(n))<=1+1e-9 for a,b in cons[:len(A)])
        if not ok: continue
        val=sum(bd[i]*w[i] for i in range(n))
        if best is None or val>best: best=val
    return best
for mx,my in [(1,1),(2,1),(1,2),(2,2),(3,1),(1,3),(3,3),(2,3),(3,2),(4,1)]:
    print(mx,my,lpbound(mx,my))
