import numpy as np
N=650
A=np.load('A.npy')
thue=np.array([1 if bin(i).count('1')%2==0 else -1 for i in range(N)],dtype=np.int64)
x=thue.copy(); g=A@x
for it in range(60):
    d=-4*x*g
    p=int(np.argmin(d))
    xp=x[p]; x[p]=-xp; g-=2*xp*A[:,p]
    e=int(x@g); e2=int(x@A@x)
    print(it,p,int(d[p]),e,e2,int(np.abs(g-A@x).max()))
