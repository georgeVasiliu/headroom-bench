import numpy as np, itertools, random
N=23
rng=np.random.default_rng(1)
def cost(B):
    lam=np.linalg.eigvalsh(B)
    if lam.min()<=-22: return -1e300
    return np.sum(np.log(22+lam))
B=np.zeros((N,N))
for i in range(N):
    for j in range(i+1,N):
        B[i,j]=B[j,i]=rng.choice([-1,1])
best=-1e300;bB=B.copy()
for sweep in range(400):
    order=[(i,j) for i in range(N) for j in range(i+1,N)]
    rng.shuffle(order)
    imp=0
    for (i,j) in order:
        B[i,j]=B[j,i]=-B[i,j]
        c=cost(B)
        if c>best+1e-12:
            best=c;bB=B.copy();imp+=1
        else:
            B[i,j]=B[j,i]=-B[i,j]
    if sweep%50==0: print(sweep, np.exp(best/2)/22**11.5)
    if imp==0: 
        # random kick
        for _ in range(5):
            i,j=rng.integers(0,N,2)
            if i!=j: B[i,j]=B[j,i]=-B[i,j]
print("ceiling est det/22^11.5 =", np.exp(best/2)/22**11.5)
lam=np.linalg.eigvalsh(bB); print(np.round(np.sort(lam)[::-1],2))
