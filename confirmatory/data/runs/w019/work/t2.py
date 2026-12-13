P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
orients=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    orients.add(norm(cur)); orients.add(norm([(-x,y) for x,y in cur]))
for o in sorted(orients):
    cnt={}
    for x,y in o:
        k=(x%2,y%2); cnt[k]=cnt.get(k,0)+1
    print(o, [cnt.get(k,0) for k in [(0,0),(0,1),(1,0),(1,1)]])
