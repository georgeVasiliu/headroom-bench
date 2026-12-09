import sys
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
def orients():
    s=set()
    cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
ORI=orients()
print(len(ORI))
def placements(W,H):
    res=[]
    for o in ORI:
        w=max(p[0] for p in o); h=max(p[1] for p in o)
        for dx in range(W-w):
            for dy in range(H-h):
                res.append(tuple((x+dx)+(y+dy)*W for x,y in o))
    return res
def solve(W,H,pl):
    # exact cover via DFS with cell-index heuristic
    cells=list(range(W*H))
    bycell=[[] for _ in range(W*H)]
    for i,p in enumerate(pl):
        for c in p: bycell[c].append(i)
    used=[False]*(W*H)
    chosen=[]
    def rec():
        # pick first free cell
        f=-1
        for c in range(W*H):
            if not used[c]: f=c; break
        if f<0: return True
        for i in bycell[f]:
            p=pl[i]
            if any(used[c] for c in p): continue
            for c in p: used[c]=True
            chosen.append(i)
            if rec(): return True
            chosen.pop()
            for c in p: used[c]=False
        return False
    if rec(): return chosen
    return None
for H in range(1,15):
    for W in range(1,15):
        if (W*H)%7: continue
        pl=placements(W,H)
        r=solve(W,H,pl)
        if r is not None:
            print("TILE",W,H,len(r))
