import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for x,y in cur]))
SH=list(sh)
print(len(SH))
def counts(s,period):
    # period = (px,py) tuple of moduli; returns count dict
    d={}
    for x,y in s:
        k=(x%period[0],y%period[1])
        d[k]=d.get(k,0)+1
    return d
for per in [(2,2),(2,4),(4,4),(3,3),(4,7),(7,4),(2,7),(7,2)]:
    cs=[counts(s,per) for s in SH]
    keys=sorted(set(k for d in cs for k in d))
    # find integer weight vectors w such that dot(cs[i],w) equal for all i
    import numpy as np
    A=np.array([[d.get(k,0) for k in keys] for d in cs])
    # null space of differences A[i]-A[0]
    M=A[1:]-A[0]
    u,sg,vt=np.linalg.svd(M)
    ns=vt[len(np.where(sg>1e-9)[0]):]
    print('period',per,'rank',len(np.where(sg>1e-9)[0]),'nullity',ns.shape[0])
    for v in ns:
        v=np.round(v).astype(int)
        # normalize
        from math import gcd
        g=0
        for t in v: g=gcd(g,abs(t))
        if g: v//=g
        vals=[int(sum(d.get(k,0)*w for k,w in zip(keys,v))) for d in cs]
        print('  w',list(zip(keys,list(v))),'sums',set(vals))
