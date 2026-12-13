import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=[tuple(s) for s in shapes]
print(len(shapes))
def placements(w,h):
    out=[]
    for s in shapes:
        sw=max(x for x,y in s)+1; sh=max(y for x,y in s)+1
        for dx in range(w-sw+1):
            for dy in range(h-sh+1):
                out.append(tuple((x+dx)*h+(y+dy) for x,y in s))
    return out
def tile(w,h, limit=None):
    # exact cover, choose first empty cell
    if w*h%7: return None
    ps=placements(w,h)
    # index by lowest cell
    bylow={}
    for p in ps:
        bylow.setdefault(min(p),[]).append(p)
    full=(1<<(w*h))-1
    sol=[]
    sys.setrecursionlimit(10000)
    def rec(mask):
        if mask==full: return True
        # find first empty
        inv=(~mask)&full
        low=(inv & -inv).bit_length()-1
        for p in bylow.get(low,[]):
            pm=0
            for c in p: pm|=1<<c
            if pm & mask: continue
            sol.append(p)
            if rec(mask|pm): return True
            sol.pop()
        return False
    if rec(0): return sol
    return None
for h in range(2,15):
    for w in range(2,15):
        if w*h%7==0 and w*h<=100:
            r=tile(w,h)
            print(w,h,'YES' if r else 'no')
