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
def solve_torus(W,H,timelimit=20.0):
    rows=set();info={}
    for si,s in enumerate(SH):
        for ox in range(W):
            for oy in range(H):
                m=0
                for (x,y) in s: m|=1<<(((x+ox)%W)*H+((y+oy)%H))
                rows.add(m); info[m]=(s,ox,oy)
    rows=list(rows);N=W*H;full=(1<<N)-1
    rbc=[[] for _ in range(N)]
    for m in rows:
        mm=m
        while mm:
            b=mm&-mm;mm^=b
            rbc[b.bit_length()-1].append(m)
    t0=time.time();sol=[]
    def rec(cov):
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
    ok=rec(0)
    return (sol,info) if ok else None
W,H=14,7
sol,info=solve_torus(W,H)
grid=[['.']*H for _ in range(W)]
import string
chars=string.digits+string.ascii_uppercase
for k,m in enumerate(sol):
    s,ox,oy=info[m]
    for (x,y) in s:
        grid[(x+ox)%W][(y+oy)%H]=chars[k]
for y in range(H):
    print(''.join(grid[x][y] for x in range(W)))
