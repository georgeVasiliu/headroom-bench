import random, time
from collections import deque
D=(7,8,9); N=504
def idx(x,y,z): return (x*8+y)*9+z
adj=[None]*N; coords=[None]*N
for x in range(7):
    for y in range(8):
        for z in range(9):
            i=idx(x,y,z); coords[i]=(x,y,z)
            adj[i]=(idx((x+1)%7,y,z),idx((x-1)%7,y,z),
                    idx(x,(y+1)%8,z),idx(x,(y-1)%8,z),
                    idx(x,y,(z+1)%9),idx(x,y,(z-1)%9))
dirmap={}
for v in range(N):
    for k,w in enumerate(adj[v]):
        dirmap[(v,w)]=k
inpath=bytearray(N); blocked=[0]*N
def load(p):
    for v in p: inpath[v]=1
    for v in p:
        for u in adj[v]: blocked[u]+=1
def unload(p):
    for v in p: inpath[v]=0
    for v in p:
        for u in adj[v]: blocked[u]=0
def grow(P,rng,noise=0.0,mom=0):
    while True:
        moved=False
        for side in (0,1):
            end=P[-1] if side==0 else P[0]
            if side==0: prev=P[-2] if len(P)>1 else -1
            else: prev=P[1] if len(P)>1 else -1
            cands=[]; bestc=99
            for w in adj[end]:
                if inpath[w] or blocked[w]!=1: continue
                c=0
                for u in adj[w]:
                    if not inpath[u] and blocked[u]==0: c+=1
                if c<bestc: bestc=c; cands=[w]
                elif c==bestc: cands.append(w)
            if not cands: continue
            if noise and rng.random()<noise:
                allc=[w for w in adj[end] if not inpath[w] and blocked[w]==1]
                w=allc[rng.randrange(len(allc))]
            elif mom and prev>=0:
                d=dirmap[(prev,end)]
                sc=[w for w in cands if dirmap[(end,w)]==d]
                w=sc[0] if sc else cands[rng.randrange(len(cands))]
            else:
                w=cands[rng.randrange(len(cands))]
            if side==0: P.append(w)
            else: P.appendleft(w)
            inpath[w]=1
            for u in adj[w]: blocked[u]+=1
            moved=True
        if not moved: return
def run(seed,tlimit,out,kmax=50,noise=0.0,restart=0.02,p1=0.15,kpow=1.0,mom=0):
    rng=random.Random(seed); t0=time.time(); best=[0]; bestlen=1; trials=0
    while time.time()-t0<tlimit*p1:
        s=[rng.randrange(N)]; load(s); P=deque(s); grow(P,rng,noise,mom); p=list(P); unload(p); trials+=1
        if len(p)>bestlen: bestlen=len(p); best=p
    cur=best
    while time.time()-t0<tlimit:
        m=len(cur); km=min(m,kmax)
        k=rng.randrange(1,km+1) if kpow==1.0 else 1+int(km*(rng.random()**kpow))
        side=rng.randrange(2); load(cur); P=deque(cur)
        if side==0:
            for _ in range(k):
                v=P.pop(); inpath[v]=0
                for u in adj[v]: blocked[u]-=1
        else:
            for _ in range(k):
                v=P.popleft(); inpath[v]=0
                for u in adj[v]: blocked[u]-=1
        grow(P,rng,noise,mom); p=list(P); unload(p); trials+=1
        if len(p)>=len(cur):
            cur=p
            if len(p)>bestlen:
                bestlen=len(p); best=p
                with open(out,'w') as f:
                    for v in best: f.write("%d %d %d\n"%coords[v])
        elif rng.random()<restart: cur=best
    return bestlen,trials
