# tabu search for low-autocorrelation binary sequence, N=178 (full-neighbourhood evaluation with numpy)
import sys, random, time
import numpy as np
N=178
def energy(a):
    a=np.asarray(a,dtype=np.int64)
    c=np.correlate(a,a,'full')[N:]
    return int((c*c).sum())
def corr(a):
    return np.correlate(a,a,'full')[N:].astype(np.int64)   # C_1..C_{N-1}
IDX=np.arange(N)
# for flip of position i: C_k changes by -2*a_i*(a_{i+k}+a_{i-k}) (terms that exist)
KS=np.arange(1,N)
IP=IDX[:,None]+KS[None,:]; IM=IDX[:,None]-KS[None,:]
VP=IP<N; VM=IM>=0
IPc=np.where(VP,IP,0); IMc=np.where(VM,IM,0)
def all_flip_energies(a,C):
    nb=(np.where(VP,a[IPc],0)+np.where(VM,a[IMc],0))        # N x (N-1)
    D=-2*a[:,None]*nb
    Cn=C[None,:]+D
    return (Cn*Cn).sum(axis=1), D
def tabu(a,budget,seed,restart_every=None):
    rng=np.random.default_rng(seed); a=np.array(a,dtype=np.int64)
    C=corr(a); E=int((C*C).sum()); best=E; ba=a.copy()
    tabu_until=np.zeros(N,dtype=np.int64); t0=time.process_time(); it=0; since=0
    while time.process_time()-t0<budget:
        it+=1
        En,D=all_flip_energies(a,C)
        ok=(tabu_until<=it)|(En<best)
        cand=np.where(ok,En,1<<60)
        m=cand.min(); ch=np.flatnonzero(cand==m); i=int(ch[rng.integers(len(ch))])
        C=C+D[i]; a[i]=-a[i]; E=int(m)
        tabu_until[i]=it+int(rng.integers(N//10,N//4))
        if E<best: best=E; ba=a.copy(); since=0
        else: since+=1
        if restart_every and since>restart_every:
            a=ba.copy()
            fl=rng.choice(N,size=N//8,replace=False); a[fl]*=-1
            C=corr(a); E=int((C*C).sum()); since=0; tabu_until[:]=0
    assert energy(ba)==best
    return best,ba,it
def legendre(p):
    qr=set((x*x)%p for x in range(1,p))
    return np.array([1]+[1 if i in qr else -1 for i in range(1,p)],dtype=np.int64)
def best_legendre():
    best=None
    for p in (179,181,173,167,191):
        L=legendre(p)
        for rot in range(p):
            s=np.roll(L,-rot)
            if p>=N:
                for off in range(p-N+1):
                    x=s[off:off+N]; e=energy(x)
                    if best is None or e<best[0]: best=(e,x.copy(),p,rot)
            else:
                x=np.concatenate([s,s[:N-p]]); e=energy(x)
                if best is None or e<best[0]: best=(e,x.copy(),p,rot)
    return best
def dump(a,fn): open(fn,'w').write(''.join('+' if v>0 else '-' for v in a)+'\n')
if __name__=='__main__':
    mode=sys.argv[1]; seed=int(sys.argv[2]); budget=float(sys.argv[3])
    rng=np.random.default_rng(seed+5)
    if mode=='rand': a=rng.choice([-1,1],size=N)
    else:
        e,a,p,rot=best_legendre(); print('legendre seed E',e,'F',N*N/2/e,'p',p,'rot',rot)
        if budget==0: dump(a,'acorr/out_leg0.txt'); sys.exit()
    b,ba,it=tabu(a,budget,seed,restart_every=(int(sys.argv[4]) if len(sys.argv)>4 else None))
    print(mode,seed,'E',b,'F',N*N/2/b,'iters',it); dump(ba,f'acorr/out_{mode}_{seed}.txt')
