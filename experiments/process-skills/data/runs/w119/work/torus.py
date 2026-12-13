import sys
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
def tile_torus(W,H,limit=300000):
    full=(1<<(W*H))-1
    bycell=[[] for _ in range(W*H)]
    seen=set()
    for s in shapes:
        w=max(x for x,y in s)+1; h=max(y for x,y in s)+1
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
    nodes=[0]
    def dfs(cov):
        nodes[0]+=1
        if nodes[0]>limit: raise RuntimeError
        if cov==full: return []
        inv=(~cov)&full; i=(inv&-inv).bit_length()-1
        for m in bycell[i]:
            if m&cov: continue
            r=dfs(cov|m)
            if r is not None: return [m]+r
        return None
    try:
        return dfs(0), nodes[0]
    except RuntimeError:
        return None,-1
for W in range(3,17):
    for H in range(W,17):
        if (W*H)%7: continue
        r,n=tile_torus(W,H)
        print(W,H, 'OK' if r is not None else ('TIMEOUT' if n<0 else 'no'), n, flush=True)
