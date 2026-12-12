import numpy as np
N=650
W=np.load('W.npy')[1:,1:]
x=np.load('best1.npy')
E=int(x@W@x)
print("E",E)
xw=np.zeros(N+1,int); xw[1:]=x
contrib=[]
for d in range(1,N+1):
    t=0;c=0
    for i in range(d,N+1,d):
        t+=xw[i]; c+=t*t
    contrib.append((c,d))
contrib.sort(reverse=True)
print("top contribs",contrib[:15])
print("sum",sum(c for c,d in contrib))
print("by n_d groups:")
import collections
# eigenvalues
w,v=np.linalg.eigh(W)
print("eigs small",w[:12])
print("eigs big",w[-3:])
for k in [0,1,2,3,5]:
    y=v[:,k]; y=np.sign(y); y[y==0]=1
    print(k,"sign E",int(y@W@y))
