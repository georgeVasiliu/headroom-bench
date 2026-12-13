PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
def orientations():
    s=set(); cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
N=47; ORS=orientations()
cover=[[0]*N for _ in range(N)]
for sh in ORS:
    mx=max(c[0] for c in sh); my=max(c[1] for c in sh)
    for dx in range(N-mx):
        for dy in range(N-my):
            for (x,y) in sh: cover[y+dy][x+dx]+=1
zero=[(x,y) for y in range(N) for x in range(N) if cover[y][x]==0]
print("uncoverable cells:",zero)
import collections
h=collections.Counter(cover[y][x] for y in range(N) for x in range(N))
print("coverage histogram:",sorted(h.items()))
print("min coverage",min(h), "cells with min:",[(x,y) for y in range(N) for x in range(N) if cover[y][x]==min(h)][:20])
