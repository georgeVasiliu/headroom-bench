import sys, random
sys.path.insert(0,'/work')
import search4 as S
from collections import deque
def check(p):
    pos={v:i for i,v in enumerate(p)}
    for i,v in enumerate(p):
        for u in S.adj[v]:
            if u in pos:
                j=pos[u]
                if abs(i-j)!=1: return (i,j,v,u)
    return None
def loop(mode, seed=1, iters=400, budget=300, kmax=50):
    rng=random.Random(seed)
    s=[rng.randrange(S.N)]; S.load(s); P=deque(s); S.grow(P,rng); cur=list(P); S.unload(cur)
    for it in range(iters):
        m=len(cur); k=rng.randrange(1,min(m-1,kmax)+1)
        side=rng.randrange(2)
        S.load(cur); P=deque(cur)
        if side==0:
            for _ in range(k):
                v=P.pop(); S.inpath[v]=0
                for u in S.adj[v]: S.blocked[u]-=1
        else:
            for _ in range(k):
                v=P.popleft(); S.inpath[v]=0
                for u in S.adj[v]: S.blocked[u]-=1
        seq=S.dfs_extend(P,budget,rng,0)
        for w in seq:
            P.append(w); S.inpath[w]=1
            for u in S.adj[w]: S.blocked[u]+=1
        if mode=='both':
            seq=S.dfs_extend(P,budget,rng,1)
            for w in reversed(seq):
                P.appendleft(w); S.inpath[w]=1
                for u in S.adj[w]: S.blocked[u]+=1
        S.grow(P,rng)
        p=list(P); S.unload(p)
        e=check(p)
        if e:
            print(mode,"bug at iter",it,e,len(p)); return
        if len(p)>=len(cur): cur=p
    print(mode,"ok")
loop('one'); loop('both')
