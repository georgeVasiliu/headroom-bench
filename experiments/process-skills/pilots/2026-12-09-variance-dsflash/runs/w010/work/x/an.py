import sys
from collections import Counter
E=set()
for ln in open(sys.argv[1]):
    t=ln.split()
    if len(t)==2: u,v=int(t[0]),int(t[1]); E.add((min(u,v),max(u,v)))
n=77
adj={i:set() for i in range(n)}
for u,v in E: adj[u].add(v); adj[v].add(u)
deg=[len(adj[i]) for i in range(n)]
print("edges",len(E),"degseq",sorted(deg,reverse=True))
# triangles
tri=0
for (u,v) in E:
    tri+=len(adj[u]&adj[v])
print("triangles",tri//3)
# bipartite?
col=[-1]*n; ok=True
for s in range(n):
    if col[s]>=0: continue
    col[s]=0; st=[s]
    while st:
        x=st.pop()
        for y in adj[x]:
            if col[y]<0: col[y]=1-col[x]; st.append(y)
            elif col[y]==col[x]: ok=False
print("bipartite",ok, "sides",Counter(col) if ok else "")
# count c5
cn={}
for w in range(n):
    nb=sorted(adj[w])
    for i in range(len(nb)):
        for j in range(i+1,len(nb)): cn[(nb[i],nb[j])]=w
c5=0
for (a,b) in E:
    for w in adj[b]:
        if w==a: continue
        for y in adj[a]:
            if y==b or y==w: continue
            x=cn.get((min(w,y),max(w,y)))
            if x is not None and x!=a and x!=b: c5+=1
print("c5",c5)
