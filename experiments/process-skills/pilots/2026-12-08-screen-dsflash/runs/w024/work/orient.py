P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=set()
cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for x,y in cur]))
sh=sorted(sh)
for s in sh:
    print(s, 'bbox', max(x for x,y in s)+1, max(y for x,y in s)+1)
