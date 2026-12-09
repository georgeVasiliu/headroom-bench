import itertools, sys
def build(q, use_orth=True):
    pts=[(a,b,c) for a in range(q) for b in range(q) for c in range(q) if (a,b,c)!=(0,0,0)]
    # normalize
    def norm(p):
        for x in p:
            if x!=0:
                inv=pow(x,q-2,q)
                return tuple((y*inv)%q for y in p)
    pts=sorted(set(norm(p) for p in pts))
    idx={p:i for i,p in enumerate(pts)}
    n=len(pts)
    adj=[set() for _ in range(n)]
    for i,p in enumerate(pts):
        for j,qq in enumerate(pts):
            if i==j: continue
            s=(p[0]*qq[0]+p[1]*qq[1]+p[2]*qq[2])%q
            if s==0: adj[i].add(j)
    return pts,adj
def counts(adj):
    n=len(adj); c4=0;c5=0
    # c4
    for a in range(n):
        for b in range(a+1,n):
            c=len(adj[a]&adj[b])
            if c>1: c4+=1
    # c5 count via brute
    for a in range(n):
        for b in adj[a]:
            if b<a: continue
            for x in adj[a]:
                if x==b: continue
                for y in adj[b]:
                    if y==a or y==x: continue
                    w=adj[x]&adj[y]
                    for z in w:
                        if z in (a,b,x,y): continue
                        c5+=1
    return c4,c5//1
for q in [5,7]:
    pts,adj=build(q)
    n=len(pts); m=sum(len(s) for s in adj)//2
    c4,c5=counts(adj)
    print(q,n,m,"c4pairs",c4,"c5",c5)
