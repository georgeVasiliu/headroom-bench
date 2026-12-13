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

def tile(W,H,limit=200000):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    n=len(cells)
    placements=[]
    for s in S:
        w=max(p[0] for p in s)+1; h=max(p[1] for p in s)+1
        for oy in range(H-h+1):
            for ox in range(W-w+1):
                placements.append(tuple(idx[(ox+dx,oy+dy)] for dx,dy in s))
    colset=[[] for _ in range(n)]
    for pi,pl in enumerate(placements):
        for c in pl: colset[c].append(pi)
    cov=bytearray(n); sol=[]; cnt=0
    def rec():
        nonlocal cnt
        cnt+=1
        if cnt>limit: raise TimeoutError
        bestn=10**9;bestopts=None
        for c in range(n):
            if not cov[c]:
                opts=[]
                for pi in colset[c]:
                    ok=True
                    for x in placements[pi]:
                        if cov[x]: ok=False;break
                    if ok: opts.append(pi)
                if len(opts)<bestn:
                    bestn=len(opts);bestopts=opts
                    if bestn<=1: break
        if bestopts is None: return True
        if bestn==0: return False
        for pi in bestopts:
            for c in placements[pi]: cov[c]=1
            sol.append(pi)
            if rec(): return True
            sol.pop()
            for c in placements[pi]: cov[c]=0
        return False
    try: r=rec()
    except TimeoutError: return None,cnt
    return r,cnt

import itertools
for W in range(4,15):
    for H in range(4,15):
        if (W*H)%7: continue
        if W>H: continue
        r,c=tile(W,H)
        print(W,H,r,c,flush=True)
