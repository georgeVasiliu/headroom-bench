import time,sys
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
ORS=orientations()
def solve_torus(W,H):
    n=W*H
    pls=set()
    for sh in ORS:
        for dx in range(W):
            for dy in range(H):
                cells=frozenset(((c[0]+dx)%W,(c[1]+dy)%H) for c in sh)
                if len(cells)==7: pls.add(cells)
    idx={(i%W,i//W):i for i in range(n)}
    pm=[]
    for cells in pls:
        m=0
        for c in cells: m|=1<<idx[c]
        pm.append((m,cells))
    bycell=[[] for _ in range(n)]
    for k,(m,cells) in enumerate(pm):
        mm=m
        while mm:
            low=mm&(-mm); i=low.bit_length()-1; bycell[i].append(k); mm^=low
    full=(1<<n)-1; found=[None]
    def rec(covered,chosen):
        if found[0]: return
        if covered==full: found[0]=list(chosen); return
        u=(~covered)&full; bestc=None; mm=u
        while mm:
            low=mm&(-mm); i=low.bit_length()-1; mm^=low
            c=[k for k in bycell[i] if not (pm[k][0]&covered)]
            if not c: return
            if bestc is None or len(c)<len(bestc):
                bestc=c
                if len(c)==1: break
        for k in bestc:
            chosen.append(k); rec(covered|pm[k][0],chosen); chosen.pop()
            if found[0]: return
    rec(0,[])
    return found[0],pm
sol,pm=solve_torus(7,14)
print("pieces",len(sol))
grid=[['.']*7 for _ in range(14)]
for i,k in enumerate(sol):
    for (x,y) in pm[k][1]:
        grid[y][x]="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"[i%62]
for row in grid: print(''.join(row))
# save placements for reuse
import json
cells=[sorted(pm[k][1]) for k in sol]
open('/work/torus714.json','w').write(json.dumps(cells))
