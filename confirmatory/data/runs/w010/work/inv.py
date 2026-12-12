from fractions import Fraction as F
from itertools import product
S=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(S)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def nullspace(p,q):
    n=p*q
    # variables: w[0..n-1], K at index n
    rows=[]
    for s in shapes:
        for tx in range(p):
            for ty in range(q):
                r=[0]*(n+1)
                for (cx,cy) in s:
                    r[((tx+cx)%p)*q+((ty+cy)%q)]+=1
                r[n]=-1
                rows.append(r)
    # gaussian elimination
    nv=n+1
    piv=0; where=[-1]*nv
    for col in range(nv):
        sel=None
        for i in range(piv,len(rows)):
            if rows[i][col]!=0: sel=i;break
        if sel is None: continue
        rows[piv],rows[sel]=rows[sel],rows[piv]
        pv=rows[piv][col]
        rows[piv]=[F(v,pv) for v in rows[piv]]
        for i in range(len(rows)):
            if i!=piv and rows[i][col]!=0:
                f=rows[i][col]
                rows[i]=[a-f*b for a,b in zip(rows[i],rows[piv])]
        where[col]=piv; piv+=1
    free=[c for c in range(nv) if where[c]==-1]
    basis=[]
    for fc in free:
        v=[F(0)]*nv; v[fc]=F(1)
        for c in range(nv):
            if where[c]!=-1:
                v[c]=-rows[where[c]][fc]
        basis.append(v)
    return basis

N=47
for p in range(1,8):
    for q in range(1,8):
        b=nullspace(p,q)
        if not b: continue
        for v in b:
            w=v[:p*q]; K=v[p*q]
            if all(x==0 for x in w): continue
            # board sum
            cnt=[[0]*q for _ in range(p)]
            for x in range(N):
                for y in range(N): cnt[x%p][y%q]+=1
            bs=sum(F(cnt[i][j])*w[i*q+j] for i in range(p) for j in range(q))
            print("period",p,q,"K=",K,"w=",[str(x) for x in w],"board=",bs)
