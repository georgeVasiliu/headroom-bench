import sys
def shapes_of(P):
    def norm(c):
        mx=min(x for x,y in c); my=min(y for x,y in c)
        return tuple(sorted((x-mx,y-my) for x,y in c))
    shapes=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
    return sorted(shapes)

def solve(P,w,h,limit=1):
    shapes=shapes_of(P)
    cells=w*h; k=len(P)
    if cells%k: return None
    idx={(x,y):y*w+x for y in range(h) for x in range(w)}
    full=(1<<cells)-1
    cov=[[] for _ in range(cells)]
    for s in shapes:
        sw=max(x for x,y in s)+1; sh=max(y for x,y in s)+1
        for oy in range(h-sh+1):
            for ox in range(w-sw+1):
                m=0
                for (x,y) in s: m|=1<<idx[(x+ox,y+oy)]
                for i in range(cells):
                    if m>>i&1: cov[i].append(m)
    sols=[]; cur_sol=[]
    def rec(used):
        if used==full:
            sols.append(list(cur_sol)); return len(sols)>=limit
        free=~used&full; i=(free&-free).bit_length()-1
        for m in cov[i]:
            if m&used==0:
                cur_sol.append(m); 
                if rec(used|m): return True
                cur_sol.pop()
        return False
    rec(0)
    return sols

print("tetromino I 4x4:", bool(solve([(0,0),(1,0),(2,0),(3,0)],4,4)))
print("L triomino 3x3?? area9/3:", bool(solve([(0,0),(1,0),(0,1)],3,3)))
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
import itertools
res=[]
for w in range(3,16):
    for h in range(3,16):
        if (w*h)%7: continue
        if solve(P,w,h): res.append((w,h))
print("heptomino rectangles:",res)
