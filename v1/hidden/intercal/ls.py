# SA with row-cycle switches on Latin squares of order 14; objective = #intercalates
import sys, random, time, math
import numpy as np
import os
N=int(os.environ.get("ICN","14"))
def count(L):
    L=np.asarray(L); inv=np.argsort(L,axis=1)
    tot=0
    for r1 in range(N):
        tau=inv[:,L[r1]]            # tau[r2][c] = col in r2 holding L[r1][c]
        t2=np.take_along_axis(tau,tau,axis=1)
        tot+=int((t2==np.arange(N)).sum())-N   # r2==r1 gives N fixed points
    return tot//4
def rowpairs(L,inv,r):
    tau=inv[:,L[r]]
    t2=np.take_along_axis(tau,tau,axis=1)
    return int((t2==np.arange(N)).sum())-N
def run(L,T0,T1,budget,seed,transpose_moves=True):
    rnd=random.Random(seed)
    L=np.array(L); cur=count(L); best=cur; bestL=L.copy()
    t0=time.process_time(); it=0
    while True:
        if it%200==0:
            el=time.process_time()-t0
            if el>budget: break
            T=T0*(T1/T0)**(el/budget)
        it+=1
        if transpose_moves and rnd.random()<0.5:
            L=L.T.copy(); 
        r1,r2=rnd.sample(range(N),2)
        inv2=np.argsort(L[r2])
        c=rnd.randrange(N); cyc=[c]; 
        x=inv2[L[r1][c]]
        while x!=c:
            cyc.append(x); x=inv2[L[r1][x]]
        if len(cyc)==N: continue
        inv=np.argsort(L,axis=1)
        old=(rowpairs(L,inv,r1)+rowpairs(L,inv,r2))
        a=L[r1,cyc].copy(); L[r1,cyc]=L[r2,cyc]; L[r2,cyc]=a
        inv=np.argsort(L,axis=1)
        new=(rowpairs(L,inv,r1)+rowpairs(L,inv,r2))
        # each intercalate involving r1 counted twice in rowpairs(r1) (two columns); pair (r1,r2) counted in both
        d=(new-old)//2
        # correct double count of pair (r1,r2): recompute exactly when accepted (cheap enough): use exact count periodically
        if d>=0 or rnd.random()<math.exp(d/T):
            cur=count(L)
            if cur>best: best=cur; bestL=L.copy()
        else:
            a=L[r1,cyc].copy(); L[r1,cyc]=L[r2,cyc]; L[r2,cyc]=a
    return best,bestL,it
if __name__=='__main__':
    seed=int(sys.argv[1]); budget=float(sys.argv[2]); start=sys.argv[3] if len(sys.argv)>3 else 'cyc'
    if start=='cyc': L=[[(r+c)%N for c in range(N)] for r in range(N)]
    else: L=[list(map(int,l.split())) for l in open(start) if l.strip()]
    T0=float(sys.argv[4]) if len(sys.argv)>4 else 1.5
    b,BL,it=run(L,T0,0.15,budget,seed)
    print('best',b,'iters',it)
    open(f'intercal/out_{start.replace("/","_")}_{seed}.txt','w').write('\n'.join(' '.join(map(str,r)) for r in BL)+'\n')
