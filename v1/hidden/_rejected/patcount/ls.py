# patcount: SA over permutations of 18 with swap moves; numpy evaluation of #distinct 7-patterns
import sys, random, time, math, itertools
import numpy as np
import os
N,K=int(os.environ.get("PN","18")),int(os.environ.get("PK","7"))
COMB=np.array(list(itertools.combinations(range(N),K)),dtype=np.int64)   # 31824 x 7
W=(N+1)**np.arange(K)
def score(p):
    v=np.asarray(p)[COMB]                       # values of subsequences
    rk=np.argsort(np.argsort(v,axis=1),axis=1)  # pattern
    code=(rk*(8**np.arange(K))).sum(axis=1)
    return len(np.unique(code))
def sa(p,budget,seed,T0=6.0,T1=0.5):
    rnd=random.Random(seed); p=list(p); cur=score(p); best=cur; bp=p[:]
    t0=time.process_time(); it=0
    while True:
        el=time.process_time()-t0
        if el>budget: break
        T=T0*(T1/T0)**(el/budget); it+=1
        i,j=rnd.sample(range(N),2)
        if rnd.random()<0.5:
            p[i],p[j]=p[j],p[i]; undo=('s',i,j)
        else:
            x=p.pop(i); p.insert(j,x); undo=('m',i,j)
        s=score(p)
        if s>=cur or rnd.random()<math.exp((s-cur)/T):
            cur=s
            if cur>best: best=cur; bp=p[:]
        else:
            if undo[0]=='s': p[i],p[j]=p[j],p[i]
            else:
                x=p.pop(j); p.insert(i,x)
    return best,bp,it
if __name__=='__main__':
    mode=sys.argv[1]; seed=int(sys.argv[2]); budget=float(sys.argv[3])
    rnd=random.Random(seed+7)
    p=list(range(1,N+1)); rnd.shuffle(p)
    print('random start',score(p))
    b,bp,it=sa(p,budget,seed)
    print(mode,seed,'best',b,'iters',it,bp)
    open(f'patcount/out_{mode}_{seed}.txt','w').write(' '.join(map(str,bp))+'\n')
