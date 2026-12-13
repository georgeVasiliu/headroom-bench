import sys, random
sys.path.insert(0,'/work')
import search4 as S
from collections import deque
rng=random.Random(1)
s=[rng.randrange(S.N)]; S.load(s); P=deque(s); S.grow(P,rng); cur=list(P); S.unload(cur)
m=len(cur); k=rng.randrange(1,min(m-1,50)+1); side=rng.randrange(2)
print("k",k,"side",side,"m",m)
S.load(cur); P=deque(cur)
if side==0:
    for _ in range(k):
        v=P.pop(); S.inpath[v]=0
        for u in S.adj[v]: S.blocked[u]-=1
else:
    for _ in range(k):
        v=P.popleft(); S.inpath[v]=0
        for u in S.adj[v]: S.blocked[u]-=1
seq0=S.dfs_extend(P,300,rng,0)
for w in seq0:
    P.append(w); S.inpath[w]=1
    for u in S.adj[w]: S.blocked[u]+=1
seq1=S.dfs_extend(P,300,rng,1)
print("seq1", seq1)
print("front", P[0], "second", P[1])
for w in seq1:
    print(w, "adjacent to front?", w in S.adj[P[0]])
