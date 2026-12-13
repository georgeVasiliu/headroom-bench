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

def tile(W,H,limit_nodes=200000):
    # bitmask DFS, cells index y*W+x
    cellidx=lambda x,y: y*W+x
    full=(1<<(W*H))-1
    bycell=[[] for _ in range(W*H)]
    for s in shapes:
        w=max(x for x,y in s)+1; h=max(y for x,y in s)+1
        for oy in range(H-h+1):
            for ox in range(W-w+1):
                m=0
                for x,y in s: m|=1<<cellidx(x+ox,y+oy)
                first=min(cellidx(x+ox,y+oy) for x,y in s)
                bycell[first].append(m)
    nodes=[0]
    def dfs(covered):
        nodes[0]+=1
        if nodes[0]>limit_nodes: raise RuntimeError
        if covered==full: return []
        # lowest uncovered
        inv = (~covered)&full
        i=(inv & -inv).bit_length()-1
        for m in bycell[i]:
            if m & covered: continue
            r=dfs(covered|m)
            if r is not None: return [m]+r
        return None
    try:
        r=dfs(0)
    except RuntimeError:
        return None,True
    return r,False

for W in range(2,22):
    for H in range(W,22):
        if (W*H)%7: continue
        r,fail=tile(W,H)
        print(W,H,'OK' if r else ('TIMEOUT' if fail else 'no'), flush=True)
