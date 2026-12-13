import sys
from functools import lru_cache

P = [(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]

def orients():
    res=set()
    cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        for refl in (False,True):
            c=[(-x,y) for (x,y) in cur] if refl else cur[:]
            mx=min(a for a,b in c); my=min(b for a,b in c)
            res.add(tuple(sorted((a-mx,b-my) for a,b in c)))
    return sorted(res)

OR=orients()

def solve(W,H,limit=1):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    placements=[]
    for o in OR:
        w=max(a for a,b in o)+1; h=max(b for a,b in o)+1
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                pl=[idx[(a+dx,b+dy)] for a,b in o]
                placements.append(sorted(pl))
    # exact cover all cells
    n=len(cells)
    cols=[[] for _ in range(n)]
    for pi,pl in enumerate(placements):
        for c in pl: cols[c].append(pi)
    used=[False]*n
    sols=[]
    def rec(rem):
        if len(sols)>=limit: return True
        if rem==0:
            sols.append(list(cur)); return len(sols)>=limit
        # choose uncovered cell with fewest options
        best=-1; bestopts=None
        for c in range(n):
            if not used[c]:
                opts=[pi for pi in cols[c] if all(not used[x] for x in placements[pi])]
                if not opts: return False
                if bestopts is None or len(opts)<len(bestopts):
                    best=c; bestopts=opts
                    if len(opts)==1: break
        for pi in bestopts:
            for x in placements[pi]: used[x]=True
            cur.append(pi)
            if rec(rem-7): return True
            cur.pop()
            for x in placements[pi]: used[x]=False
        return False
    cur=[]
    rec(W*H)
    return sols, placements

if __name__=='__main__':
    for (W,H) in [(3,7),(7,3),(4,7),(7,4),(5,7),(7,5),(6,7),(7,6),(7,7),(7,8),(7,9),(7,10),(7,11),(7,12),(7,14)]:
        sols,pl=solve(W,H,1)
        print(W,H,'area',W*H,'tileable' if sols else 'NO', len(pl))
        sys.stdout.flush()
