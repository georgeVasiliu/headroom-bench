import sys, time, numpy as np
sys.path.insert(0,'acorr'); from ls import *
e,a,p,rot=best_legendre(); print('seed',e)
C=corr(a); En,D=all_flip_energies(a,C); print('best single flip',int(En.min()))
# collect many Legendre-family candidates and descend each (1-flip steepest descent, then short tabu)
def descend(a):
    a=a.copy(); C=corr(a); E=int((C*C).sum())
    while True:
        En,D=all_flip_energies(a,C); i=int(En.argmin())
        if En[i]>=E: return E,a
        C=C+D[i]; a[i]=-a[i]; E=int(En[i])
def short_tabu(a,iters,rng,tmin=2,tmax=8):
    a=a.copy(); C=corr(a); E=int((C*C).sum()); best=E; ba=a.copy(); tu=np.zeros(N,dtype=np.int64)
    for it in range(1,iters+1):
        En,D=all_flip_energies(a,C); ok=(tu<=it)|(En<best); cand=np.where(ok,En,1<<60)
        i=int(cand.argmin()); C=C+D[i]; a[i]=-a[i]; E=int(cand[i]); tu[i]=it+int(rng.integers(tmin,tmax))
        if E<best: best=E; ba=a.copy()
    return best,ba
budget=float(sys.argv[1]); rng=np.random.default_rng(1); t0=time.process_time()
cands=[]
for p in (163,167,173,179,181,191,193):
    L=legendre(p)
    for rot in range(p):
        s=np.roll(L,-rot)
        x=s[:N] if p>=N else np.concatenate([s,s[:N-p]])
        cands.append((energy(x),p,rot,x))
cands.sort(key=lambda t:t[0]); print('top seeds',[c[0] for c in cands[:8]])
best=(1<<60,None); k=0
while time.process_time()-t0<budget:
    e0,p,rot,x=cands[k%60]; k+=1
    if k>60:
        x=x.copy(); fl=rng.choice(N,size=3,replace=False); x[fl]*=-1
    e1,y=descend(x); e2,y=short_tabu(y,400,rng)
    if e2<best[0]: best=(e2,y); print(p,rot,e0,e1,e2,round(time.process_time()-t0,1),flush=True)
print('best',best[0],'F',N*N/2/best[0]); dump(best[1],'acorr/out_polish.txt')
