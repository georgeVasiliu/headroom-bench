import sys,time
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
def solve(W,H,limit=3000000,maxtime=20):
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
    cnt=[0]; t0=time.time()
    def rec(k):
        cnt[0]+=1
        if cnt[0]>limit or (cnt[0]%4096==0 and time.time()-t0>maxtime): raise TimeoutError
        bestn=99; bestl=None
        for cc in range(N):
            if occ[cc]: continue
            l=[p for p in cov[cc] if all(not occ[q] for q in plac[p])]
            if len(l)<bestn:
                bestn=len(l); bestl=(cc,l)
                if bestn==0: break
        if bestl is None: return True
        cc,l=bestl
        if not l: return False
        for p in l:
            for q in plac[p]: occ[q]=1
            res.append(p)
            if rec(k+1): return True
            res.pop()
            for q in plac[p]: occ[q]=0
        return False
    try: ok=rec(0)
    except TimeoutError: return None
    return ok
for (W,H) in [(14,14),(14,21),(21,21),(14,28),(7,21),(21,28)]:
    if W*H%7: continue
    t=time.time(); r=solve(W,H); print(W,H,r,round(time.time()-t,1),flush=True)
