import sys
sys.setrecursionlimit(100000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for (x,y) in cur]))
S=[list(s) for s in S]
def solve(W,H,limit=2000000):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=W*H
    plac=[]
    for s in S:
        for dy in range(H):
            for dx in range(W):
                cs=[(x+dx,y+dy) for (x,y) in s]
                if all(0<=x<W and 0<=y<H for x,y in cs):
                    plac.append([idx[c] for c in cs])
    cov=[[] for _ in range(N)]
    for i,p in enumerate(plac):
        for c in p: cov[c].append(i)
    occ=[0]*N
    res=[]
    cnt=[0]
    def rec(k):
        cnt[0]+=1
        if cnt[0]>limit: raise TimeoutError
        # first uncovered
        c=-1
        for i in range(N):
            if not occ[i]: c=i; break
        if c<0:
            return True
        # min options
        bestn=99; bestl=None
        for cc in range(N):
            if occ[cc]: continue
            l=[p for p in cov[cc] if all(not occ[q] for q in plac[p])]
            if len(l)<bestn:
                bestn=len(l); bestl=(cc,l)
                if bestn==0: break
        cc,l=bestl
        if not l: return False
        for p in l:
            for q in plac[p]: occ[q]=1
            res.append(p)
            if rec(k+1): return True
            res.pop()
            for q in plac[p]: occ[q]=0
        return False
    try:
        ok=rec(0)
    except TimeoutError:
        return None
    return ok and len(res)
for (W,H) in [(7,7),(7,4),(4,7),(7,14),(14,7),(7,8),(8,7),(7,9),(9,7),(7,10),(7,11),(7,12),(7,13)]:
    if W*H%7: continue
    r=solve(W,H)
    print(W,H,r,flush=True)
