import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
OR=orients()
def vec(o,m,n):
    v=[0]*(m*n)
    for x,y in o: v[(x%m)*n+(y%n)]+=1
    return tuple(v)
for (m,n) in [(2,2),(3,3),(2,3),(3,2),(4,4),(7,1),(7,7)]:
    print("mod",m,n)
    vs=set(vec(o,m,n) for o in OR)
    for v in sorted(vs): print("  ",v)
