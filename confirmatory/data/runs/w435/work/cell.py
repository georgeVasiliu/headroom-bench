import random, sys, time

DIM=[7,8,9]

def build(axis, rng, noise):
    # cells = the two other axes; interval along 'axis'
    o=[i for i in range(3) if i!=axis]
    d1,d2=DIM[o[0]],DIM[o[1]]
    L=DIM[axis]
    cells=[(a,b) for a in range(d1) for b in range(d2)]
    usedz={}
    nbrs={}
    for (a,b) in cells:
        nbrs[(a,b)]=[((a+1)%d1,b),((a-1)%d1,b),(a,(b+1)%d2),(a,(b-1)%d2)]
    def cellof(v): return (v[o[0]],v[o[1]])
    # start
    c0=rng.choice(cells)
    z0=rng.randrange(L); dd=rng.choice([1,-1]); ln=rng.randint(3,L-1)
    iv=[(z0+dd*k)%L for k in range(ln)]
    usedz[c0]=set(iv)
    path=[]
    for z in iv:
        v=[0,0,0]; v[o[0]]=c0[0]; v[o[1]]=c0[1]; v[axis]=z
        path.append(tuple(v))
    cur=c0; cz=iv[-1]
    while True:
        opts=[]
        for c2 in nbrs[cur]:
            if c2 in usedz: continue
            forb=set()
            for c3 in nbrs[c2]:
                if c3 in usedz:
                    if c3==cur: forb |= (usedz[c3]-{cz})
                    else: forb |= usedz[c3]
            if cz in forb: continue
            best=None
            for d in (1,-1):
                l=1
                while l<L-1:
                    zz=(cz+d*(l))%L
                    if zz in forb: break
                    l+=1
                if best is None or l>best[0]: best=(l,d)
            opts.append((best[0],c2,best[1]))
        if not opts: break
        mx=max(o[0] for o in opts)
        if rng.random()<noise:
            cand=opts
        else:
            cand=[o for o in opts if o[0]>=mx-rng.choice([0,0,1])]
        ln,c2,d=rng.choice(cand)
        iv=[(cz+d*k)%L for k in range(ln)]
        usedz[c2]=set(iv)
        for z in iv:
            v=[0,0,0]; v[o[0]]=c2[0]; v[o[1]]=c2[1]; v[axis]=z
            path.append(tuple(v))
        cur=c2; cz=iv[-1]
    return path

def valid(path):
    D=DIM
    pos={v:i for i,v in enumerate(path)}
    if len(pos)!=len(path): return False
    def nb(v):
        out=[]
        for k in range(3):
            for d in (1,-1):
                w=list(v); w[k]=(w[k]+d)%D[k]; out.append(tuple(w))
        return out
    for i,v in enumerate(path):
        if i+1<len(path) and path[i+1] not in nb(v): return False
        for w in nb(v):
            j=pos.get(w)
            if j is not None and abs(j-i)!=1: return False
    return True

if __name__=='__main__':
    t0=time.time(); tl=float(sys.argv[1]) if len(sys.argv)>1 else 10
    rng=random.Random(12345)
    best=None; bestlen=0; it=0
    while time.time()-t0<tl:
        it+=1
        axis=rng.choice([0,1,2])
        p=build(axis,rng,0.25)
        if len(p)>bestlen:
            bestlen=len(p); best=p
            print("it",it,"axis",axis,"len",bestlen,round(time.time()-t0,2),flush=True)
            with open('/work/cellbest.txt','w') as f:
                for v in p: f.write("%d %d %d\n"%v)
    print("done",it,bestlen)
    print("valid",valid(best))
