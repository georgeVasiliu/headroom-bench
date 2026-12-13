import numpy as np
from scipy.optimize import linprog
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def shapes():
    out=set(); cur=P
    for r in range(4):
        for f in (0,1):
            s=[(-x if f else x,y) for (x,y) in cur]
            mx=min(a for a,b in s); my=min(b for a,b in s)
            out.add(tuple(sorted((a-mx,b-my) for a,b in s)))
        cur=[(y,-x) for (x,y) in cur]
    return sorted(out)
SH=shapes()
def bound(p,q,verbose=False):
    cells=[(x,y) for y in range(q) for x in range(p)]
    idx={c:i for i,c in enumerate(cells)}
    pls=set()
    for s in SH:
        for dy in range(q):
            for dx in range(p):
                cs=[((x+dx)%p,(y+dy)%q) for x,y in s]
                if len(set(cs))==7: pls.add(tuple(sorted(idx[c] for c in cs)))
    A=np.zeros((len(pls),len(cells)))
    for i,pp in enumerate(pls):
        for c in pp: A[i,c]=1
    res=linprog(-np.ones(len(cells)),A_ub=A,b_ub=np.ones(len(pls)),bounds=(0,None),method='highs')
    val=-res.fun
    # exact bound on 47x47 board
    tot=0.0
    for (x,y) in [(x,y) for y in range(47) for x in range(47)]:
        tot+=res.x[idx[(x%p,y%q)]]
    return val, p*q/7.0, tot
for (p,q) in [(4,7),(5,7),(7,7),(6,7),(7,8),(7,9),(7,14),(14,14),(7,4),(3,7)]:
    v,ideal,tot=bound(p,q)
    print("period %dx%d: LP=%.4f ideal=%.1f  -> 47x47 bound <= %.4f"%(p,q,v,ideal,tot),flush=True)
