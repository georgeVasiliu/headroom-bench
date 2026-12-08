import sys
sys.setrecursionlimit(10000)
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
    # bitmask rows
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    full=(1<<(W*H))-1
    # precompute placements as bitmask
    pls=[]
    for s in shapes:
        for dx in range(W):
            for dy in range(H):
                cs=[(x+dx,y+dy) for x,y in s]
                if all(0<=x<W and 0<=y<H for x,y in cs):
                    m=0
                    for c in cs: m|=1<<idx[c]
                    pls.append(m)
    pls=list(set(pls))
    # index by lowest cell
    bylow={}
    for m in pls:
        low=(m & -m).bit_length()-1
        bylow.setdefault(low,[]).append(m)
    def rec(covered):
        if covered==full: return []
        # find lowest uncovered
        inv=(~covered)&full
        low=(inv & -inv).bit_length()-1
        for m in bylow.get(low,[]):
            if (m & covered)==0:
                r=rec(covered|m)
                if r is not None: return [m]+r
        return None
    return rec(0)

for W in range(1,25):
    for H in range(1,25):
        if W*H%7: continue
        if W*H>180: continue
        r=tile(W,H)
        if r is not None:
            print(W,H,W*H//7)
