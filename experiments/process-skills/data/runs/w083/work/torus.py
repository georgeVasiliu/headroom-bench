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
def solve_torus(W,H,timelimit=8.0):
    rows=set()
    for s in SH:
        for ox in range(W):
            for oy in range(H):
                m=0
                for (x,y) in s: m|=1<<(((x+ox)%W)*H+((y+oy)%H))
                rows.add(m)
    rows=list(rows)
    N=W*H;full=(1<<N)-1
    rbc=[[] for _ in range(N)]
    for m in rows:
        mm=m
        while mm:
            b=mm&-mm;mm^=b
            rbc[b.bit_length()-1].append(m)
    t0=time.time();sol=[]
    def rec(cov):
        if time.time()-t0>timelimit: raise TimeoutError
        if cov==full: return True
        unc=full&~cov;best=None;u=unc
        while u:
            b=u&-u;ci=b.bit_length()-1;u^=b
            lst=[m for m in rbc[ci] if not(m&cov)]
            if best is None or len(lst)<len(best):
                best=lst
                if not lst: return False
        for m in best:
            sol.append(m)
            if rec(cov|m): return True
            sol.pop()
        return False
    try: ok=rec(0)
    except TimeoutError: return None
    return sol if ok else False
for (W,H) in [(7,7),(4,7),(7,4),(5,7),(6,7),(7,5),(7,6),(8,7),(9,7),(10,7),(12,7),(14,7),(7,8),(7,9),(7,10),(14,14),(16,7)]:
    r=solve_torus(W,H,5)
    print(W,H,'OK' if r else ('TIMEOUT' if r is None else 'IMPOSSIBLE'))
    sys.stdout.flush()
