import json,itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
# torus 14x7 solution from earlier
base=[(0,0),(0,6),(1,6),(2,0),(2,4),(2,5),(2,6)]
pieces=[[(0, 0), (0, 6), (1, 6), (2, 0), (2, 4), (2, 5), (2, 6)],
[(1, 0), (1, 1), (1, 2), (1, 3), (2, 1), (3, 0), (3, 1)],
[(0, 5), (1, 4), (1, 5), (13, 0), (13, 4), (13, 5), (13, 6)],
[(0, 1), (0, 2), (0, 3), (0, 4), (12, 3), (12, 4), (13, 3)],
[(2, 2), (2, 3), (3, 2), (4, 0), (4, 1), (4, 2), (4, 3)],
[(3, 3), (3, 4), (3, 5), (3, 6), (4, 4), (5, 3), (5, 4)],
[(4, 5), (4, 6), (5, 5), (6, 3), (6, 4), (6, 5), (6, 6)],
[(5, 0), (5, 1), (5, 2), (5, 6), (6, 0), (7, 0), (7, 6)],
[(6, 1), (6, 2), (7, 1), (8, 0), (8, 1), (8, 2), (8, 6)],
[(7, 2), (7, 3), (7, 4), (7, 5), (8, 3), (9, 2), (9, 3)],
[(8, 4), (8, 5), (9, 4), (10, 2), (10, 3), (10, 4), (10, 5)],
[(11, 1), (11, 2), (11, 3), (11, 4), (12, 2), (13, 1), (13, 2)],
[(9, 0), (9, 1), (9, 5), (9, 6), (10, 6), (11, 5), (11, 6)],
[(10, 0), (10, 1), (11, 0), (12, 0), (12, 1), (12, 5), (12, 6)]]
N=47
def build(ox,oy,flip=False):
    out=[]
    for ax in range(-2,6):
        for ay in range(-2,10):
            for p in pieces:
                pc=[]
                ok=True
                for (x,y) in p:
                    xx=x+14*ax+ox; yy=y+7*ay+oy
                    if flip: xx=13-xx  # mirror within block? careful
                    if not(0<=xx<N and 0<=yy<N): ok=False;break
                    pc.append((xx,yy))
                if ok: out.append(pc)
    # dedupe
    seen=set();res=[]
    for p in out:
        k=tuple(sorted(p))
        if k not in seen: seen.add(k);res.append(p)
    return res
best=None
for ox in range(14):
    for oy in range(7):
        r=build(ox,oy)
        if best is None or len(r)>len(best[0]): best=(r,ox,oy)
r,ox,oy=best
print('best count',len(r),'offset',ox,oy)
cov=set()
for p in r: cov|=set(p)
unc=[(x,y) for x in range(N) for y in range(N) if (x,y) not in cov]
print('uncovered',len(unc))
# print map of uncovered
g=[['.']*N for _ in range(N)]
for (x,y) in unc: g[y][x]='#'
for row in g: print(''.join(row))
json.dump(r,open('/work/per.json','w'))
