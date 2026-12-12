import numpy as np, math, random
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        y=x[d-1::d]
        c=np.cumsum(y)
        E+=int((c.astype(np.int64)**2).sum())
    return E
# constants
nd=[N//d for d in range(1,N+1)]
C=sum(n*(n+1)//2 for n in nd)
lb=sum((n+1)//2 for n in nd)
print("C",C,"LB(odd m only)",lb,"npairs",sum(nd))
# build c matrix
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
print("c symmetric?",(c==c.T).all(),"max",c.max())
rng=np.random.default_rng(1)
x=rng.choice([-1,1],N)
E=energy(x)
F=c@x
print("E",E,"formula",C+int(x@F))
# rotation sequences
phi=(math.sqrt(5)-1)/2
def rot(alpha,t=0.5):
    return np.array([1 if (i*alpha)%1.0 < t else -1 for i in range(1,N+1)])
for a in [phi, math.sqrt(2)-1, math.sqrt(3)-1, 0.3, 0.7, 1/3+1e-6, 0.1234567]:
    print(round(a,6), energy(rot(a)))
