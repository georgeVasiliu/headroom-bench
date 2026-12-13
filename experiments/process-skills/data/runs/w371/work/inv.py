import numpy as np, itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
O=orients()
def analyze(px,py):
    idx={(x,y):x*py+y for x in range(px) for y in range(py)}
    n=px*py
    rows=[]
    base=O[0]
    for o in O[1:]:
        for dx in range(px):
            for dy in range(py):
                v=np.zeros(n)
                for (x,y) in o: v[idx[((x+dx)%px,(y+dy)%py)]]+=1
                for (x,y) in base: v[idx[((x+dx)%px,(y+dy)%py)]]-=1
                rows.append(v)
    M=np.array(rows)
    u,s,vt=np.linalg.svd(M)
    rank=int((s>1e-8).sum())
    dim=n-rank
    print('period',px,py,'null dim',dim)
    return dim,vt[rank:]
for p in [(7,7),(14,7),(4,4),(5,5),(7,4),(4,7),(8,8),(6,7),(14,14)]:
    analyze(*p)
