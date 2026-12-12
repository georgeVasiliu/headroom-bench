import numpy as np, time
T0=time.time(); N=650
A=np.load('A.npy'); diag=np.diag(A).copy()
def energy_np(x):
    tot=0
    for d in range(1,N+1):
        cs=np.cumsum(x[d-1::d]); tot+=int(np.sum(cs*cs))
    return tot
s=''.join(ch for ch in open('solution.txt').read() if ch in '+-')
x=np.array([1 if ch=='+' else -1 for ch in s],dtype=np.int64)
E=energy_np(x); BEST=[E,x.copy()]
rng=np.random.default_rng(12345)
y=A@x
tb=np.zeros(N,dtype=np.int64)
t_end=T0+5.5
it=0
while time.time()<t_end:
    it+=1
    delta=-4*x*y+4*diag
    allowed=(tb<=it)|((E+delta)<BEST[0])
    dd=np.where(allowed,delta,np.int64(10**15))
    i=int(np.argmin(dd))
    x[i]=-x[i]; y+=2*x[i]*A[:,i]; E+=int(delta[i])
    tb[i]=it+15+int(rng.integers(0,15))
    if E<BEST[0]:
        BEST[0]=E; BEST[1]=x.copy()
        open('solution.txt','w').write(''.join('+' if v==1 else '-' for v in x)+'\n')
        print(" *",E,round(time.time()-T0,2),flush=True)
print("FINAL",BEST[0],"iters",it)
