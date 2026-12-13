import sys
def load(fn):
    adj={}
    E=[]
    for ln in open(fn):
        t=ln.split()
        if len(t)!=2: continue
        a,b=int(t[0]),int(t[1])
        adj.setdefault(a,set()).add(b); adj.setdefault(b,set()).add(a); E.append((a,b))
    return adj,E
adj,E=load(sys.argv[1])
n=77
degs=sorted((len(adj.get(i,())) for i in range(n)),reverse=True)
print("m",len(E),"degs",degs)
# triangles
tri=0
for a,b in E:
    tri+=len(adj[a]&adj[b])
print("triangles",tri//3)
# 6-cycles etc: check bipartite
# bfs coloring
from collections import deque
col={}
bad=0
for s in range(n):
    if s in col: continue
    col[s]=0; dq=deque([s])
    while dq:
        u=dq.popleft()
        for v in adj.get(u,()):
            if v not in col: col[v]=1-col[u]; dq.append(v)
            elif col[v]==col[u]: bad+=1
print("odd cycles (non-bip):", bad>0)
# girth
def girth(adj,n):
    best=10**9
    for s in range(n):
        dist={s:0}; par={s:-1}; dq=deque([s])
        while dq:
            u=dq.popleft()
            for v in adj.get(u,()):
                if v not in dist:
                    dist[v]=dist[u]+1; par[v]=u; dq.append(v)
                elif par[u]!=v:
                    best=min(best,dist[u]+dist[v]+1)
    return best
print("girth",girth(adj,n))
