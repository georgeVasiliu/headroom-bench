import sys,time
sys.setrecursionlimit(100000)
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells);my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set();cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur));SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)
placements=[]
for s in SH:
    w=max(c[0] for c in s)+1;h=max(c[1] for c in s)+1
    for ox in range(N-w+1):
        for oy in range(N-h+1):
            placements.append(tuple((x+ox)*N+(y+oy) for (x,y) in s))
NP=len(placements)
cellpl=[[] for _ in range(N*N)]
for pi,pl in enumerate(placements):
    for c in pl: cellpl[c].append(pi)
print("placements",NP,file=sys.stderr)
blocked=[0]*NP
cnt=[len(cellpl[c]) for c in range(N*N)]
occ=[False]*(N*N)
hole=[False]*(N*N)
holes_left=4
sol=[]
t0=time.time()
nodes=0
LIMIT=4000000

def place(pi):
    for c in placements[pi]:
        occ[c]=True
        for q in cellpl[c]:
            blocked[q]+=1
            if blocked[q]==1:
                for c2 in placements[q]: cnt[c2]-=1
def unplace(pi):
    for c in placements[pi]:
        occ[c]=False
        for q in cellpl[c]:
            blocked[q]-=1
            if blocked[q]==0:
                for c2 in placements[q]: cnt[c2]+=1

def search(holes_left):
    global nodes
    nodes+=1
    if nodes%200000==0:
        print("nodes",nodes,"t",round(time.time()-t0,1),"depth",len(sol),file=sys.stderr)
        if nodes>LIMIT: raise TimeoutError
    # find uncovered cell with min cnt
    best=-1;bc=10**9
    for c in range(N*N):
        if occ[c] or hole[c]: continue
        if cnt[c]<bc:
            bc=cnt[c];best=c
            if bc==0: break
    if best<0:
        return True  # all covered
    if bc==0:
        if holes_left>0:
            hole[best]=True
            if search(holes_left-1): return True
            hole[best]=False
        return False
    # try placements
    cands=[q for q in cellpl[best] if blocked[q]==0]
    for q in cands:
        sol.append(q); place(q)
        if search(holes_left): return True
        unplace(q); sol.pop()
    if holes_left>0:
        hole[best]=True
        if search(holes_left-1): return True
        hole[best]=False
    return False

try:
    ok=search(4)
    print("RESULT",ok,len(sol),"nodes",nodes,"time",round(time.time()-t0,2),file=sys.stderr)
except TimeoutError:
    print("TIMEOUT nodes",nodes,file=sys.stderr)
    ok=False
if ok:
    with open('sol_exact.txt','w') as f:
        for pi in sol:
            f.write(' '.join('%d %d'%(c//N,c%N) for c in placements[pi])+'\n')
    print("wrote", len(sol))
