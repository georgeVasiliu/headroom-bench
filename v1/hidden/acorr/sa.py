# single-flip SA with O(N) incremental update; start from best Legendre-family seed (p=163, rot=33, periodic extension)
import sys, time, math, random
import numpy as np
sys.path.insert(0,'acorr'); from ls import legendre, energy, dump, N
def sa(a,budget,seed,T0,T1):
    rnd=random.Random(seed); a=[int(v) for v in a]
    C=[0]*N
    for k in range(1,N): C[k]=sum(a[i]*a[i+k] for i in range(N-k))
    E=sum(c*c for c in C); best=E; ba=a[:]; t0=time.process_time(); it=0; T=T0
    Ca=np.array(C,dtype=np.int64); aa=np.array(a,dtype=np.int64)
    KS=np.arange(1,N)
    while True:
        if it%500==0:
            el=time.process_time()-t0
            if el>budget: break
            T=T0*(T1/T0)**(el/budget)
        it+=1
        i=rnd.randrange(N)
        # delta_k = -2 a_i (a_{i+k} + a_{i-k})
        d=np.zeros(N,dtype=np.int64)
        hi=N-i-1; lo=i
        if hi>0: d[1:hi+1]+=aa[i+1:]
        if lo>0: d[1:lo+1]+=aa[i-1::-1] if i-1>=0 else 0
        d*=-2*aa[i]
        Cn=Ca+d; En=int((Cn[1:]*Cn[1:]).sum())
        if En<=E or rnd.random()<math.exp((E-En)/T):
            Ca=Cn; aa[i]=-aa[i]; E=En
            if E<best: best=E; ba=aa.copy()
    assert energy(ba)==best
    return best,ba,it
if __name__=='__main__':
    budget=float(sys.argv[1]); T0=float(sys.argv[2]); seed=int(sys.argv[3])
    if len(sys.argv)>4 and sys.argv[4]=='rand':
        a=np.random.default_rng(seed).choice([-1,1],size=N)
    else:
        L=legendre(163); s=np.roll(L,-33); a=np.concatenate([s,s])[:N]
    print('start',energy(a))
    b,ba,it=sa(a,budget,seed,T0,2.0); print('best',b,'F',N*N/2/b,'iters',it); dump(ba,f'acorr/out_sa_{seed}_{int(T0)}.txt')
