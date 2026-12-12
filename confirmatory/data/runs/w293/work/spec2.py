import numpy as np
N=650
A=np.zeros((N,N))
for d in range(1,N+1):
    K=N//d
    for m in range(1,K+1):
        idx=np.arange(1,m+1)*d-1
        A[np.ix_(idx,idx)]+=1
w,v=np.linalg.eigh(A)
print("bottom eigs",w[:10])
for k in range(6):
    x=v[:,k]
    r=np.sign(x)
    print(k, "E=",r@A@r, "frac+=",(r>0).mean().round(3))
    # per d contribution
    E=0
    per=[]
    for d in range(1,N+1):
        t=0;e=0
        for i in range(d,N+1,d):
            t+=r[i-1];e+=t*t
        per.append(e)
    print("  per-d top:",sorted(enumerate(per,1),key=lambda z:-z[1])[:10], "sum",sum(per))
np.save('A.npy',A)
