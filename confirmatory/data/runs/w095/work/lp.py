import numpy as np
from scipy.optimize import linprog
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
S=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
B=47
for (p,q) in [(2,2),(3,3),(4,4),(5,5),(7,7),(2,7),(7,2),(3,7),(7,3),(4,7),(7,4),(5,7),(6,6),(6,7),(2,3),(3,2),(4,2),(5,3),(7,14),(14,7)]:
    cols=[]
    for s in S:
        for tx in range(p):
            for ty in range(q):
                cells=[((x+tx)%p,(y+ty)%q) for x,y in s]
                cnt={}
                for c in cells: cnt[c]=cnt.get(c,0)+1
                cols.append(cnt)
    # dedupe columns
    uniq=[]
    seen=set()
    for cnt in cols:
        k=tuple(sorted(cnt.items()))
        if k in seen: continue
        seen.add(k); uniq.append(cnt)
    residues=[(a,b) for a in range(p) for b in range(q)]
    cap=[sum(1 for x in range(B) for y in range(B) if x%p==a and y%q==b) for a,b in residues]
    A=[]; bb=[]
    for r,(a,b) in zip(range(len(residues)),residues):
        row=[cnt.get((a,b),0) for cnt in uniq]
        A.append(row); bb.append(cap[r])
    c=[-1.0]*len(uniq)
    res=linprog(c,A_ub=np.array(A),b_ub=np.array(bb),bounds=(0,None),method='highs')
    print(p,q,"LP bound=%.3f"%(-res.fun), "ceil=", int(np.ceil(-res.fun-1e-9)))
