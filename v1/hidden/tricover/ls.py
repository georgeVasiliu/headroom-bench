# SA for tricover: single-cell changes, incremental coverage via bitmasks
import sys, random, time, math, itertools
import numpy as np
R,K=31,16
def score(M):
    M=np.asarray(M); t=0
    for i,j,l in itertools.combinations(range(K),3):
        t+=len(set((9*M[:,i]+3*M[:,j]+M[:,l]).tolist()))
    return t
PAIRS=[[ (a,b) for a,b in itertools.combinations([x for x in range(K) if x!=c],2)] for c in range(K)]
PA=[np.array([p[0] for p in PAIRS[c]]) for c in range(K)]
PB=[np.array([p[1] for p in PAIRS[c]]) for c in range(K)]
POP=np.array([bin(i).count('1') for i in range(1<<9)],dtype=np.int64)
def colscore(M,c,col=None):
    # coverage summed over all triples containing column c
    if col is None: col=M[:,c]
    codes=(M[:,PA[c]]*3+M[:,PB[c]])*3+col[:,None]      # R x 105
    bits=np.bitwise_or.reduce(np.int64(1)<<codes,axis=0)
    return int((POP[bits&511]+POP[(bits>>9)&511]+POP[bits>>18]).sum())
def sa(M,budget,seed,T0=2.0,T1=0.3,frozen_rows=0):
    rnd=random.Random(seed); M=np.array(M,dtype=np.int64)
    cur=score(M); best=cur; bM=M.copy(); t0=time.process_time(); it=0; T=T0
    while True:
        if it%200==0:
            el=time.process_time()-t0
            if el>budget: break
            T=T0*(T1/T0)**(el/budget)
        it+=1
        r=rnd.randrange(frozen_rows,R); c=rnd.randrange(K)
        old=M[r,c]; a=colscore(M,c)
        M[r,c]=(old+rnd.randint(1,2))%3
        d=colscore(M,c)-a
        if d>=0 or rnd.random()<math.exp(d/T):
            cur+=d
            if cur>best: best=cur; bM=M.copy()
        else: M[r,c]=old
    assert score(bM)==best
    return best,bM,it
def linear_seed(rnd):
    # 27 rows = F_3^3, 13 columns = points of PG(2,3) as linear forms; remaining columns/rows random
    pts=[]
    for v in itertools.product(range(3),repeat=3):
        if any(v) and v[[i for i in range(3) if v[i]][0]]==1: pts.append(v)
    M=np.zeros((R,K),dtype=np.int64)
    rows=list(itertools.product(range(3),repeat=3))
    for r,x in enumerate(rows):
        for c,p in enumerate(pts): M[r,c]=sum(a*b for a,b in zip(x,p))%3
        for c in range(13,K): M[r,c]=rnd.randrange(3)
    for r in range(27,R):
        for c in range(K): M[r,c]=rnd.randrange(3)
    return M
if __name__=='__main__':
    mode=sys.argv[1]; seed=int(sys.argv[2]); budget=float(sys.argv[3])
    rnd=random.Random(seed+99)
    if mode=='rand':
        M=[[rnd.randrange(3) for _ in range(K)] for _ in range(R)]; T0=2.0
    else:
        M=linear_seed(rnd); T0=float(sys.argv[4]) if len(sys.argv)>4 else 0.6
    print('start',score(M))
    b,bM,it=sa(M,budget,seed,T0=T0)
    print(mode,seed,'best',b,'iters',it)
    open(f'tricover/out_{mode}_{seed}.txt','w').write('\n'.join(' '.join(map(str,r)) for r in bM.tolist())+'\n')
