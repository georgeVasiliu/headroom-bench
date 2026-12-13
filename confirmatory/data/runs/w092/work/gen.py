import numpy as np, random, sys, time

def build_dihedral(N):
    m=N//2
    els=[(a,b) for a in range(2) for b in range(m)]
    idx={e:i for i,e in enumerate(els)}
    L=np.zeros((N,N),dtype=np.int64)
    for i,(a,b) in enumerate(els):
        for j,(c,d) in enumerate(els):
            L[i,j]=idx[((a+c)%2,(b+(d if a==0 else -d))%m)]
    return L

def build_cyclic(N):
    return np.array([[(r+c)%N for c in range(N)] for r in range(N)],dtype=np.int64)

def build_random(N,rng):
    L=np.zeros((N,N),dtype=np.int64)
    used=[set() for _ in range(N)]
    for r in range(N):
        perm=None
        def bt(c,avail,cur):
            if c==N: return cur[:]
            cand=[s for s in avail if s not in used[c]]
            rng.shuffle(cand)
            for s in cand:
                cur.append(s)
                res=bt(c+1,avail-{s},cur)
                if res is not None: return res
                cur.pop()
            return None
        perm=bt(0,set(range(N)),[])
        for c in range(N):
            L[r,c]=perm[c]; used[c].add(perm[c])
    return L

def count_all(L,arn):
    N=L.shape[0]
    pos=np.argsort(L,axis=1)
    tot=0
    for i in range(N):
        P=pos[:,L[i]]
        PP=np.take_along_axis(P,P,axis=1)
        tot+=int(((PP==arn).sum(axis=1))[i+1:].sum())//2
    return tot

def search(L0,secs,seed,out=None,report=None):
    N=L0.shape[0]
    arn=np.arange(N)
    rng=random.Random(seed)
    L=L0.copy()
    T=L.T.copy()
    pos=np.argsort(L,axis=1)
    posT=np.argsort(T,axis=1)
    def pc(M,ps,r):
        P=ps[:,M[r]]
        PP=np.take_along_axis(P,P,axis=1)
        return ((PP==arn).sum(axis=1))//2
    def aff(M,ps,r1,r2):
        c1=pc(M,ps,r1);c2=pc(M,ps,r2)
        return int(c1.sum())-int(c1[r1])+int(c2.sum())-int(c2[r2])-int(c2[r1])
    def apply(M,ps,Mt,pst,r1,r2,cols):
        for c in cols:
            a=int(M[r1,c]);b=int(M[r2,c])
            M[r1,c]=b;M[r2,c]=a
            ps[r1,b]=c;ps[r2,a]=c
            Mt[c,r1]=b;Mt[c,r2]=a
            pst[c,b]=r1;pst[c,a]=r2
    def cycles_of(pi):
        seen=[False]*N;cyc=[]
        for s in range(N):
            if not seen[s]:
                c=[];x=s
                while not seen[x]:
                    seen[x]=True;c.append(x);x=pi[x]
                cyc.append(c)
        return cyc
    def pick(M,ps,rng):
        r1=rng.randrange(N);r2=rng.randrange(N)
        if r1==r2: return None
        pi=ps[r2][M[r1]]
        cyc=cycles_of(pi)
        c=cyc[rng.randrange(len(cyc))]
        if len(c)<2: return None
        return (r1,r2,c)
    def write(L,path):
        with open(path,'w') as f:
            for r in range(N): f.write(' '.join(str(int(v)) for v in L[r])+'\n')
    cur=count_all(L,arn); best=cur; bestL=L.copy()
    if out: write(bestL,out)
    t0=time.time(); iters=0
    while True:
        el=time.time()-t0
        if el>secs: break
        chunk=min(4.0,secs-el)
        T0=2.0;T1=0.02
        ct=time.time()
        while True:
            el2=time.time()-ct
            if el2>chunk: break
            Tmp=T0*(T1/T0)**(el2/chunk)
            iters+=1
            useT=rng.random()<0.5
            if useT:
                M,ps,Mt,pst=T,posT,L,pos
            else:
                M,ps,Mt,pst=L,pos,T,posT
            pk=pick(M,ps,rng)
            if pk is None: continue
            r1,r2,c=pk
            before=aff(M,ps,r1,r2)
            apply(M,ps,Mt,pst,r1,r2,c)
            after=aff(M,ps,r1,r2)
            d=after-before
            if d>=0 or rng.random()<2.718281828**(d/Tmp):
                cur+=d
                if cur>best:
                    best=cur;bestL=L.copy()
                    if out: write(bestL,out)
            else:
                apply(M,ps,Mt,pst,r1,r2,c)
        # perturbation
        for _ in range(rng.randrange(2,8)):
            useT=rng.random()<0.5
            if useT: M,ps,Mt,pst=T,posT,L,pos
            else: M,ps,Mt,pst=L,pos,T,posT
            pk=pick(M,ps,rng)
            if pk is not None: apply(M,ps,Mt,pst,*pk)
        cur=count_all(L,arn)
    return best,bestL,iters

if __name__=='__main__':
    N=int(sys.argv[1]);secs=float(sys.argv[2]);seed=int(sys.argv[3])
    kind=sys.argv[4] if len(sys.argv)>4 else 'd'
    out=sys.argv[5] if len(sys.argv)>5 else None
    if kind=='d': L0=build_dihedral(N)
    elif kind=='c': L0=build_cyclic(N)
    else: L0=build_random(N,random.Random(seed))
    print('start count',count_all(L0,np.arange(N)))
    b,bl,it=search(L0,secs,seed,out)
    print('N',N,'seed',seed,'kind',kind,'best',b,'iters',it)
