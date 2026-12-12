import numpy as np
from scipy.optimize import linprog
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orient():
    cur=list(P); out=set()
    for _ in range(4):
        for mir in (0,1):
            q=[((-x if mir else x),y) for (x,y) in cur]
            mx=min(a for a,b in q); my=min(b for a,b in q)
            out.add(tuple(sorted((a-mx,b-my) for a,b in q)))
        cur=[(y,-x) for (x,y) in cur]
    return sorted(out)
OR=orient()
N=47
def bound(p,q):
    nv=p*q
    idx=lambda r,c: r*p+c
    A=[];b=[]
    for s in OR:
        for dy in range(q):
            for dx in range(p):
                row=np.zeros(nv)
                for (x,y) in s: row[idx((y+dy)%q,(x+dx)%p)]+=1
                A.append(row); b.append(1.0)
    cnt=np.zeros((q,p))
    for y in range(N):
        for x in range(N): cnt[y%q][x%p]+=1
    cvec=np.array([cnt[r][c] for r in range(q) for c in range(p)])
    res=linprog(cvec,A_eq=np.array(A),b_eq=np.array(b),bounds=(0,None),method='highs')
    return res.fun, res.status
for (p,q) in [(2,2),(3,3),(4,4),(5,5),(6,6),(7,7),(4,7),(7,4),(7,8),(8,7),(8,8),(5,7),(7,5),(6,7),(7,6),(3,7),(7,3),(9,9),(5,10),(6,8),(10,10),(12,12),(14,14)]:
    f,st=bound(p,q)
    print(p,q,st,round(f,3) if f is not None else None, round(f/7,2) if f is not None else None)
