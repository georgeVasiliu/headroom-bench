import numpy as np, random, sys, time, os

N=20
ar=np.arange(N)

def count_all(L):
    pos=np.argsort(L,axis=1)
    tot=0
    for i in range(N):
        P=pos[:,L[i]]
        PP=np.take_along_axis(P,P,axis=1)
        cnt=((PP==ar).sum(axis=1))//2
        tot+=int(cnt[i+1:].sum())
    return tot

def group_table(elems, op):
    idx={e:i for i,e in enumerate(elems)}
    L=np.zeros((N,N),dtype=np.int64)
    for i,e in enumerate(elems):
        for j,f in enumerate(elems):
            L[i,j]=idx[op(e,f)]
    return L

def d20():
    els=[(a,b) for a in range(2) for b in range(10)]
    def op(x,y):
        a,b=x; c,d=y
        return ((a+c)%2,(b+(d if a==0 else -d))%10)
    return group_table(els,op)

def pc_all(L,pos,r):
    P=pos[:,L[r]]
    PP=np.take_along_axis(P,P,axis=1)
    return ((PP==ar).sum(axis=1))//2

def affected_sum(L,pos,r1,r2):
    c1=pc_all(L,pos,r1); c2=pc_all(L,pos,r2)
    s=int(c1.sum())-int(c1[r1])+int(c2.sum())-int(c2[r2])-int(c2[r1])
    return s

def cycles_of(pi):
    seen=[False]*N
    cyc=[]
    for s in range(N):
        if not seen[s]:
            c=[]
            x=s
            while not seen[x]:
                seen[x]=True
                c.append(x)
                x=pi[x]
            cyc.append(c)
    return cyc

def write_sol(L,path):
    with open(path,'w') as f:
        for r in range(N):
            f.write(' '.join(str(int(v)) for v in L[r])+'\n')

def anneal(L, secs, T0, T1, seed, best=None, bestc=-1, out='/work/best.txt'):
    rng=random.Random(seed)
    L=L.copy()
    pos=np.argsort(L,axis=1)
    cur=count_all(L)
    if cur>bestc:
        bestc=cur; best=L.copy()
        write_sol(best,out)
    t0=time.time()
    iters=0
    rnd=rng.random; rint=rng.randrange
    while True:
        if iters%256==0:
            el=time.time()-t0
            if el>secs: break
            T=T0*(T1/T0)**(el/secs)
        iters+=1
        r1=rint(N); r2=rint(N)
        if r1==r2: continue
        pi=pos[r2][L[r1]]
        cyc=cycles_of(pi)
        c=cyc[rint(len(cyc))]
        if len(c)<2: continue
        before=affected_sum(L,pos,r1,r2)
        # apply swap on columns c
        for col in c:
            a=int(L[r1,col]); b=int(L[r2,col])
            L[r1,col]=b; L[r2,col]=a
            pos[r1,b]=col; pos[r2,a]=col
        after=affected_sum(L,pos,r1,r2)
        d=after-before
        if d>=0 or rnd()<pow(2.718281828, d/T):
            cur+=d
            if cur>bestc:
                bestc=cur; best=L.copy()
                write_sol(best,out)
        else:
            # revert
            for col in c:
                a=int(L[r1,col]); b=int(L[r2,col])
                L[r1,col]=b; L[r2,col]=a
                pos[r1,b]=col; pos[r2,a]=col
    return best,bestc,iters,cur

if __name__=='__main__':
    secs=float(sys.argv[1]) if len(sys.argv)>1 else 10
    seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
    T0=float(sys.argv[3]) if len(sys.argv)>3 else 2.0
    T1=float(sys.argv[4]) if len(sys.argv)>4 else 0.05
    L=d20()
    b,bc,it,cur=anneal(L,secs,T0,T1,seed)
    print('seed',seed,'T',T0,T1,'best',bc,'iters',it,'rate',it/secs)
