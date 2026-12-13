import numpy as np, random
N=650
# build K (1-based indices 0..N-1 for i=1..N)
K=np.zeros((N,N),dtype=np.int64)
for d in range(1,N+1):
    L=N//d
    idx=np.arange(d,N+1,d)  # positions
    # for i,j multiples of d: weight = L - max(i,j)/d + 1
    k=idx//d  # 1..L
    w=L-np.maximum.outer(k,k)+1
    K[np.ix_(idx-1,idx-1)]+=w
print("K done, sum diag",K.diagonal().sum(), "total pairs", K.sum()/ (N*N)*0 + 0)
def E(x):
    return int(x@K@x)
def Edirect(x):
    tot=0
    for d in range(1,N+1):
        s=0
        for i in range(d,N+1,d):
            s+=x[i-1]; tot+=s*s
    return tot
rng=np.random.default_rng(1)
x=rng.integers(0,2,N)*2-1
print("check",E(x),Edirect(x))
def show(name,x):
    print(name, E(x), "d1",Edirect.__name__)
# constructions
one=np.ones(N,dtype=np.int64)
alt=np.array([1 if i%2==1 else -1 for i in range(1,N+1)],dtype=np.int64)
p4=np.array([1 if i%4 in (1,2) else -1 for i in range(1,N+1)],dtype=np.int64)
def tm(i):
    return (-1)**bin(i).count('1')
tma=np.array([tm(i) for i in range(1,N+1)],dtype=np.int64)
def rs(i):
    # Rudin-Shapiro
    pass
print("all + :",E(one))
print("alt   :",E(alt))
print("++--  :",E(p4))
print("thue  :",E(tma))
vals=[E(rng.integers(0,2,N)*2-1) for _ in range(20)]
print("random mean/min",np.mean(vals),min(vals))
# eigenvalue bound
w=np.linalg.eigvalsh(K.astype(float))
print("lam_min",w[0],"*N",w[0]*N, "lam_max",w[-1])
# per-d contribution for random and alt
def per_d(x):
    out=[]
    for d in range(1,N+1):
        s=0;t=0
        for i in range(d,N+1,d):
            s+=x[i-1]; t+=s*s
        out.append(t)
    return out
pa=per_d(alt); pr=per_d(rng.integers(0,2,N)*2-1)
print("alt per-d first 12",pa[:12])
print("rand per-d first 12",pr[:12])
