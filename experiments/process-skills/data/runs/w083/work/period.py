import time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells);my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set();cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur));SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)
def solve_torus(W,H,tl=10.0):
    rows=set();info={}
    for s in SH:
        for ox in range(W):
            for oy in range(H):
                m=0
                for (x,y) in s: m|=1<<(((x+ox)%W)*H+((y+oy)%H))
                if m not in rows: rows.add(m);info[m]=(s,ox,oy)
    rows=list(rows);Nn=W*H;full=(1<<Nn)-1
    rbc=[[] for _ in range(Nn)]
    for m in rows:
        mm=m
        while mm:
            b=mm&-mm;mm^=b
            rbc[b.bit_length()-1].append(m)
    t0=time.time();sol=[]
    def rec(cov):
        if time.time()-t0>tl: raise TimeoutError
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
    return [info[m] for m in sol] if ok else None
for (W,H) in [(47,7),(47,14),(42,7),(21,7),(28,7),(35,7)]:
    r=solve_torus(W,H,8)
    print(W,H,'OK' if r else ('TIMEOUT' if r is None else 'IMPOSSIBLE'))
