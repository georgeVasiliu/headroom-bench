# apdisc: beam search over x_1, x_2, ... (state = running sums S_d for all d), numpy-vectorised over the beam
import sys, time, numpy as np
n=650; W=int(sys.argv[1])
DIV=[np.array([d for d in range(1,i+1) if i%d==0]) for i in range(n+1)]
t0=time.process_time()
S=np.zeros((1,n+1),dtype=np.int64); X=np.zeros((1,n+1),dtype=np.int8); E=np.zeros(1,dtype=np.int64)
for i in range(1,n+1):
    ds=DIV[i]; cur=S[:,ds]
    ep=E+((cur+1)**2).sum(axis=1); em=E+((cur-1)**2).sum(axis=1)
    allE=np.concatenate([ep,em]); k=len(E)
    # diversity-free plain beam; tie-break by |S| mass to prefer balanced states
    order=np.argsort(allE,kind='stable')[:W]
    par=order%k; sign=np.where(order<k,1,-1)
    S=S[par].copy(); X=X[par].copy(); E=allE[order]
    S[:,ds]+=sign[:,None]; X[:,i]=sign
b=int(np.argmin(E)); print('beam',W,'E',int(E[b]),'score',10**9//int(E[b]),'cpu',round(time.process_time()-t0,1))
open('apdisc/out_beam_%d.txt'%W,'w').write(''.join('+' if v>0 else '-' for v in X[b,1:])+'\n')
