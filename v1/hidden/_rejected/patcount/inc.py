# patcount: SA with adjacent transpositions (positions i,i+1 or values v,v+1) and incremental pattern counts
import sys, random, time, math, itertools
import numpy as np
import os
N,K=int(os.environ.get("PN","18")),int(os.environ.get("PK","7"))
COMB=np.array(list(itertools.combinations(range(N),K)),dtype=np.int64)
P8=8**np.arange(K)
def codes(p,rows):
    v=p[COMB[rows]]
    rk=np.argsort(np.argsort(v,axis=1),axis=1)
    return (rk*P8).sum(axis=1)
member=np.zeros((len(COMB),N),dtype=bool)
for c in range(K): member[np.arange(len(COMB)),COMB[:,c]]=True
PAIR={}
for i in range(N):
    for j in range(i+1,N): PAIR[(i,j)]=np.flatnonzero(member[:,i]&member[:,j])
SWAPIDX=None
def sa(p,budget,seed,T0=3.0,T1=0.3):
    rnd=random.Random(seed); p=np.array(p,dtype=np.int64)
    code=codes(p,np.arange(len(COMB))); cnt=np.zeros(8**K,dtype=np.int32)
    np.add.at(cnt,code,1); cur=int((cnt>0).sum()); best=cur; bp=p.copy()
    t0=time.process_time(); it=0; T=T0
    while True:
        if it%50==0:
            el=time.process_time()-t0
            if el>budget: break
            T=T0*(T1/T0)**(el/budget)
        it+=1
        if False:
            i=rnd.randrange(N-1); j=i+1; posswap=True
        else:
            v=rnd.randrange(1,N); i=int(np.flatnonzero(p==v)[0]); j=int(np.flatnonzero(p==v+1)[0])
            if i>j: i,j=j,i
            posswap=False
        rows=PAIR[(i,j)]
        oldc=code[rows]
        p[i],p[j]=p[j],p[i]
        newc=codes(p,rows)
        allc=np.union1d(oldc,newc)
        nzb=int((cnt[allc]>0).sum())
        np.subtract.at(cnt,oldc,1); np.add.at(cnt,newc,1)
        d=int((cnt[allc]>0).sum())-nzb
        if d>=0 or rnd.random()<math.exp(d/T):
            cur+=d; code[rows]=newc
            if posswap: code=code[SWAPIDX[i]]
            if cur>best: best=cur; bp=p.copy()
        else:
            np.subtract.at(cnt,newc,1); np.add.at(cnt,oldc,1); p[i],p[j]=p[j],p[i]
    return best,bp.tolist(),it
if __name__=='__main__':
    seed=int(sys.argv[1]); budget=float(sys.argv[2])
    rnd=random.Random(seed+7)
    if len(sys.argv)>3: p=[int(x) for x in open(sys.argv[3]).read().split()]; T0=1.0
    else: p=list(range(1,N+1)); rnd.shuffle(p); T0=3.0
    b,bp,it=sa(p,budget,seed,T0=T0)
    sys.path.insert(0,'patcount'); from ls import score
    assert score(bp)==b
    print('inc',seed,'best',b,'iters',it,bp)
    open(f'patcount/out_inc_{seed}.txt','w').write(' '.join(map(str,bp))+'\n')
