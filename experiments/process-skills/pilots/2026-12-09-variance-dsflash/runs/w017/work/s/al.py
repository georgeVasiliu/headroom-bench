import itertools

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

def build(q, form):
    pts=[(a,b) for a in range(q) for b in range(q)]
    idx={p:i for i,p in enumerate(pts)}
    n=len(pts); adj=[[] for _ in range(n)]; E=0
    for i in range(n):
        for j in range(i+1,n):
            if form(pts[i],pts[j],q):
                adj[i].append(j); adj[j].append(i); E+=1
    return n,adj,E

forms = {
 'ac=b+d': lambda p,r,q:(p[0]*r[0]-p[1]-r[1])%q==0,
 'ac=b+d+1': lambda p,r,q:(p[0]*r[0]-p[1]-r[1]-1)%q==0,
 'ac+bd=1': lambda p,r,q:(p[0]*r[0]+p[1]*r[1]-1)%q==0,
 'ac+bd=0': lambda p,r,q:(p[0]*r[0]+p[1]*r[1])%q==0,
}
for q in [5,7,8,9]:
    for name,f in forms.items():
        n,adj,E=build(q,f)
        res=check(n,adj)
        print(q,name,n,E,res)
