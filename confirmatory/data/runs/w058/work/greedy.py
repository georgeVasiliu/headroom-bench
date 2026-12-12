import sys
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
def placements():
    out=[]
    for s in shapes:
        mw=max(c[0] for c in s)+1; mh=max(c[1] for c in s)+1
        for ty in range(N-mh+1):
            for tx in range(N-mw+1):
                out.append(tuple((tx+c[0],ty+c[1]) for c in s))
    return out
PL=placements()
print('placements',len(PL))
def greedy(order):
    used=set(); res=[]
    bycell={}
    for i,pl in enumerate(order):
        for c in pl: bycell.setdefault(c,[]).append(i)
    for y in range(N):
        for x in range(N):
            if (x,y) in used: continue
            for i in bycell.get((x,y),[]):
                pl=order[i]
                if all(c not in used for c in pl):
                    res.append(pl); used.update(pl); break
    return res
import random
random.seed(1)
best=None
for trial in range(30):
    o=list(PL)
    random.shuffle(o)
    r=greedy(o)
    if best is None or len(r)>len(best): best=r; print('greedy',len(r),flush=True)
with open('solution.txt','w') as f:
    for pl in best:
        f.write(' '.join('%d %d'%c for c in pl)+'\n')
print('wrote',len(best))
