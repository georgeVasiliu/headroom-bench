import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
O=orients()
print(len(O),O)
def placements(W,H):
    out=[]
    for o in O:
        mw=max(x for x,y in o); mh=max(y for x,y in o)
        for dx in range(W-mw):
            for dy in range(H-mh):
                cells=tuple((x+dx)*H+(y+dy) for x,y in o)
                out.append(cells)
    return out
def solve(W,H,limit=1):
    N=W*H
    pl=placements(W,H)
    # exact cover with all cells
    from functools import lru_cache
    # DLX-ish using sets
    bycell=[[] for _ in range(N)]
    for i,p in enumerate(pl):
        for c in p: bycell[c].append(i)
    sols=[]
    used=[False]*N
    def rec(rem, cur):
        if not rem:
            sols.append(cur[:]); return len(sols)>=limit
        # pick cell with fewest options
        best=None; bl=None
        for c in rem:
            l=[i for i in bycell[c] if not any(used[x] for x in pl[i])]
            if bl is None or len(l)<bl:
                bl=len(l); best=c
                if bl==0: return False
        for i in bycell[best]:
            p=pl[i]
            if any(used[x] for x in p): continue
            for x in p: used[x]=True
            nr=[c for c in rem if c not in p]
            cur.append(p)
            if rec(nr,cur): return True
            cur.pop()
            for x in p: used[x]=False
        return False
    rec(list(range(N)),[])
    return sols
if __name__=='__main__':
    import time
    for (W,H) in [(7,7),(14,7),(7,14),(7,4),(14,14),(21,7),(47,35)]:
        t=time.time()
        s=solve(W,H,1)
        print(W,H,'ok' if s else 'no', round(time.time()-t,2))
        sys.stdout.flush()
