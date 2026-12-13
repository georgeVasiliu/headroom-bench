P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
W,H=7,14
cells=[(x,y) for y in range(H) for x in range(W)]
n=len(cells); idx={c:i for i,c in enumerate(cells)}
plcs=set()
for s in shapes:
    for dx in range(W):
        for dy in range(H):
            plcs.add(tuple(sorted(idx[((x+dx)%W,(y+dy)%H)] for x,y in s)))
plcs=list(plcs)
colrows=[[] for _ in range(n)]
for pi,p in enumerate(plcs):
    for c in p: colrows[c].append(pi)
covered=[False]*n; sol=[]
def rec():
    best=-1;bo=10**9
    for c in range(n):
        if not covered[c]:
            o=[pi for pi in colrows[c] if not any(covered[x] for x in plcs[pi])]
            if len(o)<bo: bo=len(o);best=c
            if bo<=1: break
    if best==-1: return True
    if bo==0: return False
    o=[pi for pi in colrows[best] if not any(covered[x] for x in plcs[pi])]
    for pi in o:
        for x in plcs[pi]: covered[x]=True
        sol.append(pi)
        if rec(): return True
        sol.pop()
        for x in plcs[pi]: covered[x]=False
    return False
print(rec(), len(sol))
# print as grid with letters
g=[['.']*W for _ in range(H)]
import string
for i,pi in enumerate(sol):
    ch=string.ascii_uppercase[i]
    for ci in plcs[pi]:
        x,y=cells[ci]; g[y][x]=ch
for row in g: print(''.join(row))
