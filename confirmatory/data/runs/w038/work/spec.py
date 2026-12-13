import numpy as np
N=650
A=np.zeros((N,N))
for i in range(1,N+1):
    for j in range(i,N+1):
        g=np.gcd(i,j); s=0
        for d in range(1,g+1):
            if g%d==0: s+= N//d - j//d + 1
        A[i-1,j-1]=s; A[j-1,i-1]=s
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; tot+=t*t
    return tot
w,V=np.linalg.eigh(A)
print("lowest eigs",w[:6])
for k in range(4):
    v=V[:,k]
    x=[0]+[1 if v[i-1]>0 else -1 for i in range(1,N+1)]
    print("eig",k,w[k],"rounded E",E(x))
    x2=[0]+[1 if v[i-1]>=0 else -1 for i in range(1,N+1)]
    print("   variant",E(x2))
# also: mixed - pick largest |v| signs? try random rotations in low eigenspace
rng=np.random.default_rng(0)
best=10**9
for t in range(200):
    c=rng.normal(size=6)
    v=V[:,:6]@c
    x=[0]+[1 if v[i-1]>0 else -1 for i in range(1,N+1)]
    e=E(x)
    if e<best: best=e;bx=x
print("best random combo",best)
np.save('/work/vmin.npy',V[:,0])
