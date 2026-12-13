import sys, time
P = [(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur)); SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)

def placements(W,H):
    res=[]
    for s in SH:
        w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
        for ox in range(W-w+1):
            for oy in range(H-h+1):
                cells=tuple(sorted((c[0]+ox,c[1]+oy) for c in s))
                res.append(cells)
    return res

def solve_exact(W,H,timelimit=10):
    # exact cover of WxH by pieces, DLX
    pls=placements(W,H)
    idx={}
    for x in range(W):
        for y in range(H):
            idx[(x,y)]=x*H+y
    N=W*H
    # DLX arrays
    # column headers 0..N-1, plus root N
    ncols=N
    size=[0]*(ncols+1)
    L=[0]*(ncols+1); R=[0]*(ncols+1); U=[0]*(ncols+1); D=[0]*(ncols+1)
    # root = ncols
    for i in range(ncols+1):
        L[i]=i-1 if i>0 else ncols
        R[i]=i+1 if i<ncols else 0
        U[i]=i; D[i]=i
    # node arrays
    col=[]; rowid=[]; sz=list(size)
    # We'll append nodes
    nodeL=[];nodeR=[];nodeU=[];nodeD=[]
    # header nodes are indices 0..ncols
    for i in range(ncols+1):
        nodeL.append(L[i]);nodeR.append(R[i]);nodeU.append(U[i]);nodeD.append(D[i]);col.append(i);rowid.append(-1)
    # hmm mixing; simpler: implement with lists of nodes
    return None

# simpler: use algorithm X with sets and heuristics, on bitmask rows
def solve_rect(W,H,timelimit=10.0):
    pls=placements(W,H)
    N=W*H
    rows=[]
    for cells in pls:
        m=0
        for (x,y) in cells: m|=1<<(x*H+y)
        rows.append((m,cells))
    full=(1<<N)-1
    rows_by_cell=[[] for _ in range(N)]
    for i,(m,c) in enumerate(rows):
        for (x,y) in c: rows_by_cell[x*H+y].append(i)
    t0=time.time()
    sol=[]
    def rec(covered):
        if time.time()-t0>timelimit: raise TimeoutError
        if covered==full: return True
        # choose uncovered cell with fewest available rows
        best=-1;bestlist=None
        unc=full & ~covered
        # iterate cells
        u=unc
        while u:
            b=u&-u; ci=b.bit_length()-1; u^=b
            lst=[i for i in rows_by_cell[ci] if rows[i][0]&covered==0]
            if bestlist is None or len(lst)<len(bestlist):
                bestlist=lst; best=ci
                if len(lst)==0: break
        if not bestlist: return False
        for i in bestlist:
            m,c=rows[i]
            sol.append(c)
            if rec(covered|m): return True
            sol.pop()
        return False
    try:
        ok=rec(0)
    except TimeoutError:
        return None
    return sol if ok else False

for (W,H) in [(4,7),(7,4),(7,7),(2,7),(14,2),(7,14),(3,7),(6,7)]:
    r=solve_rect(W,H,5)
    print(W,H, 'OK' if r else ('TIMEOUT' if r is None else 'IMPOSSIBLE'), (len(r) if r else ''))
