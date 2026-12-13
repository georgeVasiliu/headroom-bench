import time,sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells);my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set();cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur));SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)

def solve_rect(W,H,timelimit=8.0):
    rows=[]
    for s in SH:
        w=max(c[0] for c in s)+1;h=max(c[1] for c in s)+1
        for ox in range(W-w+1):
            for oy in range(H-h+1):
                m=0
                for (x,y) in s: m|=1<<((x+ox)*H+(y+oy))
                rows.append(m)
    N=W*H; full=(1<<N)-1
    rows_by_cell=[[] for _ in range(N)]
    for i,m in enumerate(rows):
        mm=m
        while mm:
            b=mm&-mm; mm^=b
            rows_by_cell[b.bit_length()-1].append(m)
    t0=time.time()
    sol=[]
    def rec(covered):
        if time.time()-t0>timelimit: raise TimeoutError
        if covered==full: return True
        unc=full&~covered
        bestlist=None
        u=unc
        while u:
            b=u&-u; ci=b.bit_length()-1; u^=b
            lst=[m for m in rows_by_cell[ci] if not (m&covered)]
            if bestlist is None or len(lst)<len(bestlist):
                bestlist=lst
                if not lst: return False
        for m in bestlist:
            sol.append(m)
            if rec(covered|m): return True
            sol.pop()
        return False
    try:
        ok=rec(0)
    except TimeoutError:
        return None
    return sol if ok else False

for (W,H) in [(7,10),(10,7),(14,14),(7,20),(8,7),(9,7),(10,14),(12,14),(7,21),(4,14),(6,14),(5,14),(16,7),(15,7)]:
    r=solve_rect(W,H,6)
    print(W,H,'OK' if r else ('TIMEOUT' if r is None else 'IMPOSSIBLE'))
    sys.stdout.flush()
