import numpy as np, time
N=650
A=np.load('A.npy')
thue=np.array([1 if bin(i).count('1')%2==0 else -1 for i in range(N)],dtype=np.int64)
x=thue.copy(); g=A@x
t0=time.time(); cnt=0
while True:
    d=-4*x*g
    p=int(np.argmin(d))
    if d[p]>=0: break
    xp=x[p]; x[p]=-xp; g-=2*xp*A[:,p]
    cnt+=1
    if cnt%2000==0: print(cnt, int(x@g), time.time()-t0, flush=True)
    if time.time()-t0>8: break
print('flips',cnt,'E',int(x@g),'time',time.time()-t0)
