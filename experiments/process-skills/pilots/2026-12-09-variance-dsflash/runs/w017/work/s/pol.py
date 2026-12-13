import itertools, sys

def pg2(q):
    # points of PG(2,q): normalized triples
    pts=[]
    def norm(v):
        # make first nonzero coord 1
        for c in v:
            if c%q!=0:
                inv=pow(c,q-2,q) if q>2 else c
                return tuple((x*inv)%q for x in v)
        return None
    seen=set()
    for x in range(q):
        for y in range(q):
            for z in range(q):
                if (x,y,z)==(0,0,0): continue
                n=norm((x,y,z))
                if n not in seen:
                    seen.add(n); pts.append(n)
    return pts

def check(n, adj):
    adj=[set(a) for a in adj]
    cn={}
    for w in range(n):
        nb=sorted(adj[w])
        for i in range(len(nb)):
            for j in range(i+1,len(nb)):
                a,b=nb[i],nb[j]
                if (a,b) in cn: return ('C4',a,cn[(a,b)],b,w)
                cn[(a,b)]=w; cn[(b,a)]=w
    for (a,b) in list(cn.keys()):
        if a<b:
            for w in range(n):
                if w==a or w==b: continue
                x=cn.get((a,w),-1)
                if x==-1 or x==b: continue
                y=cn.get((b,w),-1)
                if y==-1 or y==a or y==x: continue
                return ('C5',a,b,y,w,x)
    return None

for q in [3,5,7]:
    pts=pg2(q); n=len(pts)
    adj=[[] for _ in range(n)]
    E=0
    for i in range(n):
        for j in range(i+1,n):
            d=sum(pts[i][k]*pts[j][k] for k in range(3))%q
            if d==0:
                adj[i].append(j); adj[j].append(i); E+=1
    # note loops (absolute points) excluded since i<j
    print(q, n, E, 'deg', sorted(len(a) for a in adj)[:3], max(len(a) for a in adj))
    print('  cycle?', check(n,adj))
