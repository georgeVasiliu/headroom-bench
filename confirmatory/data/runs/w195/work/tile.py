import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)

def tile(W,H,limit=2000000):
    # DLX over cells; placements
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    n=len(cells)
    placements=[]
    for s in S:
        w=max(p[0] for p in s)+1; h=max(p[1] for p in s)+1
        for oy in range(H-h+1):
            for ox in range(W-w+1):
                cs=tuple(idx[(ox+dx,oy+dy)] for dx,dy in s)
                placements.append(cs)
    # build DLX
    # columns: n cells
    colset=[set() for _ in range(n)]
    for pi,pl in enumerate(placements):
        for c in pl: colset[c].add(pi)
    cov=[False]*n
    sol=[]
    cnt=0
    def rec():
        nonlocal cnt
        cnt+=1
        if cnt>limit: raise TimeoutError
        # find uncovered cell with fewest options
        best=-1;bestn=10**9;bestopts=None
        for c in range(n):
            if not cov[c]:
                opts=[pi for pi in colset[c] if all(not cov[x] for x in placements[pi])]
                if len(opts)<bestn:
                    bestn=len(opts);best=c;bestopts=opts
                    if bestn==0: break
        if best==-1: return True
        if bestn==0: return False
        for pi in bestopts:
            pl=placements[pi]
            for c in pl: cov[c]=True
            sol.append(pi)
            if rec(): return True
            sol.pop()
            for c in pl: cov[c]=False
        return False
    try:
        r=rec()
    except TimeoutError:
        return None,cnt
    return r,cnt

for (W,H) in [(7,3),(7,4),(7,5),(7,6),(7,7),(7,8),(7,9),(7,10),(7,11),(7,12),(7,13),(7,14),(6,7),(4,7),(14,3),(14,4),(14,5),(14,6),(14,7)]:
    r,c=tile(W,H)
    print(W,H,r,c,flush=True)
