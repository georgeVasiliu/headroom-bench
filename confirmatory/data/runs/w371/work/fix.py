import json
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
TP=[[(0, 0), (0, 6), (1, 6), (2, 0), (2, 4), (2, 5), (2, 6)],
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
found=[]
for tp in TP:
    ts=set(tp); f=None
    for o in O:
        for tx in range(14):
            for ty in range(7):
                s={((x+tx)%14,(y+ty)%7) for x,y in o}
                if s==ts: f=(o,(tx,ty)); break
            if f: break
        if f: break
    assert f, tp
    found.append(f)
print('all torus pieces decoded')
N=47
def build(dx,dy):
    out={}
    for o,(tx,ty) in found:
        for a in range(-4,5):
            for b in range(-8,9):
                pc=[(x+tx+14*a+dx, y+ty+7*b+dy) for x,y in o]
                if all(0<=x<N and 0<=y<N for x,y in pc):
                    out[tuple(sorted(pc))]=pc
    return list(out.values())
best=None
for dx in range(14):
    for dy in range(7):
        r=build(dx,dy)
        if best is None or len(r)>len(best[0]): best=(r,dx,dy)
r,dx,dy=best
print('best',len(r),dx,dy)
cov=set()
for p in r: cov|=set(map(tuple,p))
print('uncovered',N*N-len(cov))
interior=[[tuple(c) for c in p] for p in r if all(x<42 and y<42 for x,y in p)]
print('interior pieces',len(interior),'cells',sum(len(p) for p in interior))
fr=json.load(open('frame.json'))
cells=fr['cells']
fpieces=[[tuple(cells[i]) for i in p] for p in fr['sel']]
allp=interior+fpieces
used=set(); ok=True
for p in allp:
    for c in p:
        if c in used: ok=False
        used.add(c)
print('disjoint',ok,'total',len(allp),'covered',len(used))
json.dump({'interior':interior,'frame':fpieces},open('parts.json','w'))
with open('solution.txt','w') as f:
    for p in allp:
        f.write(' '.join('%d %d'%(x,y) for x,y in p)+'\n')
