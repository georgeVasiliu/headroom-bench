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
bycell=[[] for _ in range(W*H)]
seen=set()
placements=[]
for s in shapes:
    for oy in range(H):
        for ox in range(W):
            m=0
            for x,y in s:
                c=((y+oy)%H)*W+((x+ox)%W)
                m|=1<<c
            if m in seen: continue
            seen.add(m)
            first=min(((y+oy)%H)*W+((x+ox)%W) for x,y in s)
            bycell[first].append(m)
            placements.append(m)
def dfs(cov):
    if cov==full: return []
    inv=(~cov)&full; i=(inv&-inv).bit_length()-1
    for m in bycell[i]:
        if m&cov: continue
        r=dfs(cov|m)
        if r is not None: return [m]+r
    return None
sol=dfs(0)
print(len(sol))
grid=[['.']*W for _ in range(H)]
for idx,m in enumerate(sol):
    for c in range(W*H):
        if m>>c&1: grid[c//W][c%W]="0123456789abcdefghij"[idx]
for row in grid: print(''.join(row))
# check wrap in x: any piece with cells in both x<2 and x>4?
for idx,m in enumerate(sol):
    xs=[c%W for c in range(W*H) if m>>c&1]
    ys=[c//W for c in range(W*H) if m>>c&1]
    if max(xs)-min(xs)>2 or max(ys)-min(ys)>3: print('wrap piece',idx,xs,ys)
