import numpy as np, math
N=650
nd=[N//d for d in range(1,N+1)]
C=sum(n*(n+1)//2 for n in nd)
c=np.zeros((N,N),dtype=np.int64)
for i in range(1,N+1):
    for j in range(1,N+1):
        if i==j: continue
        g=math.gcd(i,j)
        s=0
        for d in range(1,g+1):
            if g%d==0:
                s+= N//d - max(i//d,j//d) + 1
        c[i-1,j-1]=s
print("C",C,"sum c_ij^2",(c**2).sum()/2)
rng=np.random.default_rng(7)
Es=[]
for t in range(20):
    x=rng.choice([-1,1],N).astype(np.int64)
    Es.append(C+int(x@(c@x)))
print("mean",np.mean(Es),"std",np.std(Es),"min",min(Es),"max",max(Es))
