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
def tile(W,H,limit=2000000):
    idx={(x,y):y*W+x for y in range(H) for x in range(W)}
    full=(1<<(W*H))-1
    pls=set()
    for s in shapes:
        for dx in range(W):
            for dy in range(H):
                cs=[(x+dx,y+dy) for x,y in s]
                if all(0<=x<W and 0<=y<H for x,y in cs):
                    m=0
                    for c in cs: m|=1<<idx[c]
                    pls.add(m)
    bylow={}
    for m in pls:
        low=(m & -m).bit_length()-1
        bylow.setdefault(low,[]).append(m)
    cnt=[0]
    def rec(covered):
        cnt[0]+=1
        if cnt[0]>limit: raise TimeoutError
        if covered==full: return []
        inv=(~covered)&full
        low=(inv & -inv).bit_length()-1
        for m in bylow.get(low,[]):
            if (m & covered)==0:
                r=rec(covered|m)
                if r is not None: return [m]+r
        return None
    try:
        return rec(0)
    except TimeoutError:
        return 'TO'
for W in range(1,31):
    for H in range(W,31):
        if W*H%7: continue
        if W*H>250: continue
        r=tile(W,H)
        print(W,H,W*H//7, 'TO' if r=='TO' else ('YES' if r else 'no'),flush=True)
