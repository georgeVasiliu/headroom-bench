P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
W,H=7,14
NC=W*H
opts=[[] for _ in range(NC)]
for s in shapes:
    for dy in range(H):
        for dx in range(W):
            cells=[((dx+a)%W,(dy+b)%H) for a,b in s]
            if len(set(cells))<7: continue
            idx=sorted(y*W+x for x,y in cells)
            for c in idx: opts[c].append(tuple(idx))
for c in range(NC): opts[c]=sorted(set(opts[c]))
cov=[False]*NC; sol=[]
def dfs():
    bestc=-1;bestl=None
    for c in range(NC):
        if not cov[c]:
            lst=[o for o in opts[c] if not any(cov[i] for i in o)]
            if not lst: return False
            if bestl is None or len(lst)<len(bestl): bestc=c;bestl=lst
            if len(bestl)==1: break
    if bestc<0: return True
    for o in bestl:
        for i in o: cov[i]=True
        sol.append(o)
        if dfs(): return True
        sol.pop()
        for i in o: cov[i]=False
    return False
print(dfs(), len(sol))
# print pattern picture
grid=[['.']*W for _ in range(H)]
for k,t in enumerate(sol):
    for i in t:
        grid[i//W][i%W]="%X"%(k%16)
for r in grid: print(' '.join(r))
import json
json.dump([[ (i//W,i%W) for i in t] for t in sol], open('pattern714.json','w'))
