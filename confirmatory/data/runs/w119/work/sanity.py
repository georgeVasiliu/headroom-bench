P=[(i,0) for i in range(7)]  # 1x7 bar
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tile(W,H):
    full=(1<<(W*H))-1
    bycell=[[] for _ in range(W*H)]
    for s in shapes:
        w=max(x for x,y in s)+1; h=max(y for x,y in s)+1
        for oy in range(H-h+1):
            for ox in range(W-w+1):
                m=0
                for x,y in s: m|=1<<((y+oy)*W+x+ox)
                first=min((y+oy)*W+x+ox for x,y in s)
                bycell[first].append(m)
    def dfs(cov):
        if cov==full: return []
        inv=(~cov)&full; i=(inv&-inv).bit_length()-1
        for m in bycell[i]:
            if m&cov: continue
            r=dfs(cov|m)
            if r is not None: return [m]+r
        return None
    return dfs(0)
print(len(tile(7,7)))
