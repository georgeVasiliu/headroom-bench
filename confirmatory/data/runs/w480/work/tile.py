import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)

def solve(w,h,limit=1):
    cells=w*h
    if cells%7: return None
    idx={(x,y):y*w+x for y in range(h) for x in range(w)}
    placements=[[] for _ in range(cells)]
    for s in shapes:
        sw=max(x for x,y in s)+1; sh=max(y for x,y in s)+1
        for oy in range(h-sh+1):
            for ox in range(w-sw+1):
                m=0; ok=True
                for (x,y) in s:
                    m|=1<<idx[(x+ox,y+oy)]
                # store
                placements[0].append(m)
    pl=placements[0]
    full=(1<<cells)-1
    # for each cell, placements covering it
    cov=[[] for _ in range(cells)]
    for m in pl:
        for i in range(cells):
            if m>>i&1: cov[i].append(m)
    sols=[]
    def rec(used):
        if used==full:
            sols.append(list(cur_sol)); return len(sols)>=limit
        # lowest uncovered
        free=~used&full
        i=(free&-free).bit_length()-1
        for m in cov[i]:
            if m&used==0:
                cur_sol.append(m); used|=m
                if rec(used): return True
                used^=m; cur_sol.pop()
        return False
    cur_sol=[]
    rec(0)
    return sols

import itertools
for w,h in [(7,4),(7,7),(7,8),(7,5),(7,6),(7,3),(4,7),(5,7),(6,7),(8,7),(9,7),(10,7),(11,7),(12,7),(14,7),(14,14),(4,14),(7,9),(7,10),(7,11),(7,12),(7,13)]:
    if (w*h)%7: print(w,h,"skip"); continue
    r=solve(w,h)
    print(w,h,"OK" if r else "NO")
