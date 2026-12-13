import sys
sys.setrecursionlimit(10000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def ors(P):
    S=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        for f in (1,-1):
            q=[(f*x,y) for x,y in cur]
            mx=min(a for a,b in q); my=min(b for a,b in q)
            S.add(tuple(sorted((a-mx,b-my) for a,b in q)))
    return sorted(S)
O=ors(P)
# pockets per orientation
pockets=[]
for o in O:
    S=set(o); mx=max(x for x,y in o); my=max(y for x,y in o)
    pk=None
    for x in range(mx+1):
        for y in range(my+1):
            if (x,y) in S: continue
            nb=sum(1 for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)) if (x+dx,y+dy) in S)
            if nb==3: pk=(x,y)
    pockets.append(pk)

def cellsof(oi,ox,oy): return frozenset((x+ox,y+oy) for x,y in O[oi])

# filler options: given a pocket cell q and the 3 neighbours of q occupied by the piece
# compute all placements of any orientation that cover q and avoid those 3 cells
def fillers(q, blocked):
    res=[]
    for oi,o in enumerate(O):
        for c in o:
            ox=q[0]-c[0]; oy=q[1]-c[1]
            cs=cellsof(oi,ox,oy)
            if cs & blocked: continue
            res.append((oi,ox,oy,cs))
    return res

pieces=[]  # list of (oi,ox,oy)
occ={}
def add(oi,ox,oy):
    cs=cellsof(oi,ox,oy)
    for c in cs: occ[c]=(oi,ox,oy)
    pieces.append((oi,ox,oy))
def rem():
    oi,ox,oy=pieces.pop()
    for c in cellsof(oi,ox,oy): del occ[c]

def pocket_of(oi,ox,oy):
    p=pockets[oi]; return (p[0]+ox,p[1]+oy)

# neighbours of pocket that belong to the piece
def blocked_of(oi,ox,oy):
    q=pocket_of(oi,ox,oy)
    cs=cellsof(oi,ox,oy)
    return frozenset((q[0]+dx,q[1]+dy) for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)) if (q[0]+dx,q[1]+dy) in cs)

nodes=0
solutions=[]
LIMIT=int(sys.argv[1]) if len(sys.argv)>1 else 2000000
def dfs(depth):
    global nodes
    nodes+=1
    if nodes>LIMIT: return
    # find first piece with unfilled pocket
    tgt=None
    for (oi,ox,oy) in pieces:
        q=pocket_of(oi,ox,oy)
        if q not in occ: tgt=(oi,ox,oy); break
    if tgt is None:
        solutions.append(list(pieces)); return
    oi,ox,oy=tgt
    q=pocket_of(oi,ox,oy)
    blocked=blocked_of(oi,ox,oy)|frozenset(occ.keys())
    for (fj,fx,fy,cs) in fillers(q,blocked):
        # new piece must not have its own pocket already occupied
        npq=pocket_of(fj,fx,fy)
        if npq in occ or npq in cs: continue
        add(fj,fx,fy)
        dfs(depth+1)
        rem()
        if len(solutions)>=1: return

add(0,0,0)
dfs(0)
print("nodes",nodes,"solutions",len(solutions))
if solutions:
    s=solutions[0]
    print(len(s))
    for t in s: print(t)
    xs=[c[0] for c in occ]; ys=[c[1] for c in occ]
    print("bbox",min(xs),max(xs),min(ys),max(ys),"cells",len(occ))
