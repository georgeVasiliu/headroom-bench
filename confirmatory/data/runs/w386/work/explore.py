import itertools, sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    S=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
    return [sorted(s) for s in S]
O=orients()
print(len(O))
for o in O: print(o)
N=47
# placements
pls=[]
for o in O:
    w=max(x for x,y in o); h=max(y for x,y in o)
    for dx in range(N-w):
        for dy in range(N-h):
            pls.append(tuple(sorted((x+dx,y+dy) for x,y in o)))
print("placements",len(pls))
# linear coloring invariant check
for m in range(2,10):
    for a in range(m):
        for b in range(m):
            if a==0 and b==0: continue
            sums=set()
            for pl in pls:
                sums.add(sum((a*x+b*y)%m for x,y in pl))
            if len(sums)==1:
                print("invariant",m,a,b,sums)
