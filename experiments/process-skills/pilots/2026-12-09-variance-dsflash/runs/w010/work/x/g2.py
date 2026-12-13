import itertools
from collections import Counter
N=77
E=set()
for ln in open('er8.txt'):
    u,v=map(int,ln.split()); E.add((min(u,v),max(u,v)))
adj={i:set() for i in range(73)}
for u,v in E: adj[u].add(v); adj[v].add(u)
def cnmap(adj):
    cn={}
    for w,nb in adj.items():
        nb=sorted(nb)
        for i in range(len(nb)):
            for j in range(i+1,len(nb)): cn[(nb[i],nb[j])]=w
    return cn
cn=cnmap(adj)
c5=[]
for (a,b) in E:
    for w in adj[b]:
        if w==a: continue
        for y in adj[a]:
            if y in (b,w): continue
            x=cn.get((min(w,y),max(w,y)))
            if x is not None and x not in (a,b): c5.append((a,b,w,x,y))
print("c5",len(c5))
vc=Counter()
for c in c5:
    for v in set(c): vc[v]+=1
print("vert cov counts top:", vc.most_common(12))
print("vertices in any c5:", len(vc))
# greedy vertex removal
cur=set(E); rem=[]
adj2={i:set(adj[i]) for i in range(73)}
def count5(adjx,Ecur):
    cnx=cnmap({i:adjx[i] for i in range(73)})
    cnt=0
    for (a,b) in Ecur:
        for w in adjx[b]:
            if w==a: continue
            for y in adjx[a]:
                if y in (b,w): continue
                x=cnx.get((min(w,y),max(w,y)))
                if x is not None and x not in (a,b): cnt+=1
    return cnt
print("verify count",count5(adj2,cur))
