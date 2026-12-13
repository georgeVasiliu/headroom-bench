import numpy as np, time, sys
N=650
A=np.load('A.npy'); diag=np.diag(A).copy()
def Eof(x): 
    S=np.cumsum(x); c=np.array([N//m for m in range(1,N+1)]); return None
def energy_np(x):
    tot=0
    for d in range(1,N+1):
        cs=np.cumsum(x[d-1::d]); tot+=int(np.sum(cs*cs))
    return tot
def write_sol(x,path='solution.txt'):
    open(path,'w').write(''.join('+' if v==1 else '-' for v in x)+'\n')

def tabu_search(x0, iters, tenure, rng, tlimit, best_global, path='solution.txt', verbose=True):
    x=x0.astype(np.int64).copy()
    y=A@x; E=int(x@y)
    tabu=np.zeros(N,dtype=np.int64)
    bE,bx=E,x.copy()
    t0=time.time()
    for it in range(1,iters+1):
        if (it&1023)==0 and time.time()-t0>tlimit: break
        delta=-4*x*y+4*diag
        allowed=(tabu<=it)
        # aspiration
        if not allowed.all():
            allowed |= (E+delta)<best_global[0]
        if not allowed.any():
            tabu[:]=0; allowed[:]=True
        dd=np.where(allowed,delta,np.int64(10**15))
        i=int(np.argmin(dd))
        x[i]=-x[i]; y+=2*x[i]*A[:,i]; E+=int(delta[i])
        tabu[i]=it+tenure+rng.integers(0,tenure)
        if E<bE:
            bE,bx=E,x.copy()
            if E<best_global[0]:
                best_global[0]=E; best_global[1]=x.copy()
                if verbose: print("  new global",E,"it",it,flush=True)
                write_sol(x,path)
    return bE,bx

if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
    tl=float(sys.argv[2]) if len(sys.argv)>2 else 30
    mb=np.load('mult_best.npy').astype(np.int64)
    bg=[energy_np(mb),mb.copy()]
    print("seed mult E",bg[0],flush=True)
    t0=time.time()
    cur=mb
    while time.time()-t0<tl:
        e,bx=tabu_search(cur, 200000, 15, rng, min(5,tl), bg)
        # perturb from best
        cur=bg[1].copy()
        k=rng.integers(5,40)
        idx=rng.choice(N,k,replace=False); cur[idx]*=-1
    print("final best",bg[0],flush=True)
    write_sol(bg[1])
