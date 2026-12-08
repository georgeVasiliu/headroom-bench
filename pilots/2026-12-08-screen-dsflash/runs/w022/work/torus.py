import sys
sys.setrecursionlimit(100000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
def tile(W,H):
    idx=lambda x,y:(y%H)*W+(x%W)
    full=(1<<(W*H))-1
    pls=set()
    for s in shapes:
        for dx in range(W):
            for dy in range(H):
                m=0
                for x,y in s: m|=1<<idx(x+dx,y+dy)
                if bin(m).count('1')==7: pls.add(m)
    bylow={}
    for m in pls:
        low=(m&-m).bit_length()-1
        bylow.setdefault(low,[]).append(m)
    def rec(cov):
        if cov==full: return []
        inv=(~cov)&full
        low=(inv&-inv).bit_length()-1
        for m in bylow.get(low,[]):
            if (m&cov)==0:
                r=rec(cov|m)
                if r is not None: return [m]+r
        return None
    return rec(0)
for W in range(1,22):
    for H in range(1,22):
        if W*H%7: continue
        if W*H>200: continue
        r=tile(W,H)
        if r: print('TORUS',W,H,len(r))
