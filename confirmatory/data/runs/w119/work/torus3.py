import sys, random
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
W,H=7,14
full=(1<<(W*H))-1
# for each shape, placements: unwrapped offset, wrapped mask, lexmin
opts=[]  # list of (mask, firstcell, unwrapped cells)
seen=set()
for s in shapes:
    for oy in range(H):
        for ox in range(W):
            cells=[((y+oy)%H)*W+((x+ox)%W) for x,y in s]
            m=0
            for c in cells: m|=1<<c
            if m in seen: continue
            seen.add(m)
            first=min(cells)
            opts.append((m,first,[(x+ox,y+oy) for x,y in s]))
bycell=[[] for _ in range(W*H)]
for o in opts: bycell[o[1]].append(o)
def dfs(cov, order_rng):
    if cov==full: return []
    inv=(~cov)&full; i=(inv&-inv).bit_length()-1
    lst=list(bycell[i]); order_rng.shuffle(lst)
    for m,first,cells in lst:
        if m&cov: continue
        r=dfs(cov|m,order_rng)
        if r is not None: return [(m,cells)]+r
    return None
sol=dfs(0,random.Random(7))
print(len(sol))
with open('/work/pattern.txt','w') as f:
    for m,cells in sol:
        f.write(' '.join('%d %d'%(x,y) for x,y in cells)+'\n')
print(open('/work/pattern.txt').read())
