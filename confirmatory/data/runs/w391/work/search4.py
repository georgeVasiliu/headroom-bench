import random, time, sys, os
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
inpath=bytearray(N); blocked=[0]*N
def load(p):
    for v in p: inpath[v]=1
    for v in p:
        for u in adj[v]: blocked[u]+=1
def unload(p):
    for v in p: inpath[v]=0
    for v in p:
        for u in adj[v]: blocked[u]=0

def cands_of(end):
    out=[]
    for w in adj[end]:
        if inpath[w] or blocked[w]!=1: continue
        c=0
        for u in adj[w]:
            if not inpath[u] and blocked[u]==0: c+=1
        out.append((c,w))
    return out

def grow(P,rng):
    while True:
        moved=False
        for side in (0,1):
            end=P[-1] if side==0 else P[0]
            cs=cands_of(end)
            if not cs: continue
            m=min(c for c,w in cs)
            ch=[w for c,w in cs if c==m]
            w=ch[rng.randrange(len(ch))]
            if side==0: P.append(w)
            else: P.appendleft(w)
            inpath[w]=1
            for u in adj[w]: blocked[u]+=1
            moved=True
        if not moved: return

def dfs_extend(P, budget, rng, side=0):
    best=[0,[]]; cur=[]; cnt=[0]
    def rec():
        cnt[0]+=1
        if len(cur)>best[0]:
            best[0]=len(cur); best[1]=list(cur)
        if cnt[0]>=budget: return
        end=P[-1] if side==0 else P[0]
        cs=cands_of(end)
        if not cs: return
        cs.sort()
        i=0
        while i<len(cs):
            j=i
            while j<len(cs) and cs[j][0]==cs[i][0]: j+=1
            grp=cs[i:j]; rng.shuffle(grp); cs[i:j]=grp
            i=j
        for c,w in cs:
            if side==0: P.append(w)
            else: P.appendleft(w)
            inpath[w]=1
            for u in adj[w]: blocked[u]+=1
            cur.append(w)
            rec()
            cur.pop()
            if side==0: P.pop()
            else: P.popleft()
            inpath[w]=0
            for u in adj[w]: blocked[u]-=1
            if cnt[0]>=budget: return
    rec()
    return best[1]

def valid(p):
    pos={v:i for i,v in enumerate(p)}
    if len(pos)!=len(p): return False
    for i,v in enumerate(p):
        for u in adj[v]:
            j=pos.get(u)
            if j is not None and abs(i-j)!=1: return False
    return True

def write_sol(best, out):
    if not valid(best): return
    tmp=out+'.tmp'
    with open(tmp,'w') as f:
        for v in best: f.write("%d %d %d\n"%coords[v])
    os.replace(tmp,out)

def read_sol(path):
    p=[]
    with open(path) as f:
        for ln in f:
            t=ln.split()
            if t: p.append(idx(int(t[0]),int(t[1]),int(t[2])))
    return p

def run(seed,tlimit,out,budget=20000,kmax=50,p1=0.08,mode='one',init=None):
    rng=random.Random(seed); t0=time.time()
    best=[0]; bestlen=1
    if init:
        try:
            p=read_sol(init)
            best=p; bestlen=len(p)
        except Exception: pass
    trials=0
    while time.time()-t0<tlimit*p1:
        s=[rng.randrange(N)]; load(s); P=deque(s); grow(P,rng); p=list(P); unload(p); trials+=1
        if len(p)>bestlen: bestlen=len(p); best=p
    cur=best
    while time.time()-t0<tlimit:
        m=len(cur); k=rng.randrange(1,min(m-1,kmax)+1)
        side=rng.randrange(2)
        load(cur); P=deque(cur)
        if side==0:
            for _ in range(k):
                v=P.pop(); inpath[v]=0
                for u in adj[v]: blocked[u]-=1
        else:
            for _ in range(k):
                v=P.popleft(); inpath[v]=0
                for u in adj[v]: blocked[u]-=1
        seq=dfs_extend(P,budget,rng,0)
        for w in seq:
            P.append(w); inpath[w]=1
            for u in adj[w]: blocked[u]+=1
        if mode=='both':
            seq=dfs_extend(P,budget,rng,1)
            for w in seq:
                P.appendleft(w); inpath[w]=1
                for u in adj[w]: blocked[u]+=1
        grow(P,rng)
        p=list(P); unload(p); trials+=1
        if len(p)>=len(cur):
            cur=p
            if len(p)>bestlen:
                bestlen=len(p); best=p
                write_sol(best,out)
    return bestlen,trials

if __name__=='__main__':
    seed=int(sys.argv[1]); tl=float(sys.argv[2]); out=sys.argv[3]
    kw=eval(sys.argv[4]) if len(sys.argv)>4 else {}
    print("RESULT", run(seed,tl,out,**kw), kw, flush=True)
