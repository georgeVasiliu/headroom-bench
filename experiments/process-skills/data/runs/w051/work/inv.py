import itertools
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def analyze(p):
    # color classes (x mod p, y mod p)
    vecs=set()
    for s in shapes:
        for tx in range(p):
            for ty in range(p):
                cnt=[0]*(p*p)
                for (x,y) in s:
                    cnt[((x+tx)%p)*p+((y+ty)%p)]+=1
                vecs.add(tuple(cnt))
    C=[0]*(p*p)
    for x in range(N):
        for y in range(N):
            C[(x%p)*p+(y%p)]+=1
    return sorted(vecs),C
for p in [2,3]:
    vecs,C=analyze(p)
    print('p=',p,'nvec',len(vecs))
    print('C=',C)
    for v in vecs: print(v)
