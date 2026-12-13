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
                if abs(i-j)!=1:
                    return (i,j,v,u)
    return None

# monkeypatch run to check each iteration
rng=random.Random(1)
best=[0]; bestlen=1
for it in range(300):
    s=[rng.randrange(S.N)]; S.load(s); P=deque(s); S.grow(P,rng); p=list(P); S.unload(p)
    e=check(p)
    if e: print("grow bug", e, len(p)); break
else: print("grow ok")
# test dfs
for it in range(300):
    s=[rng.randrange(S.N)]; S.load(s); P=deque(s); S.grow(P,rng)
    seq=S.dfs_extend(P,500,rng,0)
    for w in seq:
        P.append(w); S.inpath[w]=1
        for u in S.adj[w]: S.blocked[u]+=1
    S.grow(P,rng)
    p=list(P); S.unload(p)
    e=check(p)
    if e:
        print("dfs bug", e, len(p)); break
else: print("dfs ok")
