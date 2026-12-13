import random, math, time, sys
NX,NY,NZ=7,8,9
def cid(x,y): return (x%NX)*NY+(y%NY)
def xy(c): return (c//NY, c%NY)
# row serpentine column path
order=[]
for y in range(NY):
    xs=range(NX) if y%2==0 else range(NX-1,-1,-1)
    for x in xs: order.append(cid(x,y))
idxof={c:i for i,c in enumerate(order)}
# path edges set
path_edges=set()
for i in range(len(order)-1):
    a,b=order[i],order[i+1]
    path_edges.add((min(a,b),max(a,b)))
# grid edges
grid_edges=[]
for y in range(NY):
    for x in range(NX):
        c=cid(x,y)
        for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
            d=cid(x+dx,y+dy)
            if c<d: grid_edges.append((c,d))
nonpath=[e for e in grid_edges if e not in path_edges]
print('cols',len(order),'grid edges',len(grid_edges),'nonpath',len(nonpath))
# precompute for each column its position in order
pos={c:i for i,c in enumerate(order)}
# evaluate lengths
def intervals(L, a0=0):
    S=[None]*len(order)
    a=a0
    for i,l in enumerate(L):
        S[i]=set((a+k)%NZ for k in range(l))
        a=(a+l-1)%NZ
    return S
def cost(L, a0=0):
    S=intervals(L,a0)
    pen=0
    for i in range(len(L)-1):
        if L[i]+L[i+1]>10: pen += (L[i]+L[i+1]-10)*10
    for (u,v) in nonpath:
        i,j=pos[u],pos[v]
        inter=len(S[i]&S[j])
        pen += inter*5
    return pen
def run(seconds, seed=0):
    random.seed(seed)
    n=len(order)
    L=[4]*n
    a0=0
    bestL=L[:]; bestpen=cost(L,a0); bestsum=sum(L)
    T=2.0
    t0=time.time(); it=0
    while time.time()-t0<seconds:
        it+=1
        i=random.randrange(n)
        old=L[i]
        new=random.randint(1,8)
        if new==old: continue
        L[i]=new
        if random.random()<0.1: a0=random.randrange(NZ)
        p=cost(L,a0)
        s=sum(L)
        # energy
        E=p*100 - s
        # use current energy compare
        # recompute old energy? approximate with best? use simulated anneal on E
        if not hasattr(run,'curE'): pass
        # We'll use a separate curE variable via closure
        L[i]=old
    return
# better SA with explicit current
def sa(seconds, seed=0, start=None, a0start=0):
    random.seed(seed)
    n=len(order)
    L=start[:] if start else [4]*n
    a0=a0start
    p=cost(L,a0); s=sum(L)
    curE=p*100 - s
    best=(curE,p,s,L[:],a0)
    T=5.0
    t0=time.time(); it=0
    while time.time()-t0<seconds:
        it+=1
        i=random.randrange(n)
        old=L[i]
        new=random.randint(1,8)
        if new==old: continue
        olda=a0
        L[i]=new
        if random.random()<0.05: a0=random.randrange(NZ)
        p2=cost(L,a0); s2=sum(L)
        E2=p2*100 - s2
        if E2<=curE or random.random()<math.exp((curE-E2)/T):
            curE=E2; p=p2; s=s2
        else:
            L[i]=old; a0=olda
        T*=0.99995
        if T<0.05: T=0.05
        if (p,s) < (best[1],-best[2]) or (p<best[1]) or (p==best[1] and s>best[2]):
            if p<best[1] or (p==best[1] and s>best[2]):
                best=(curE,p,s,L[:],a0)
    return best,it
if __name__=='__main__':
    secs=float(sys.argv[1]) if len(sys.argv)>1 else 10
    for seed in range(5):
        best,it=sa(secs/5, seed)
        print('seed',seed,'pen',best[1],'sum',best[2],'a0',best[4],'L',best[3])
