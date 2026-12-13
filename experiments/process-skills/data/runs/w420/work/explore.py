import numpy as np
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        s=0
        for i in range(d,N+1,d):
            s+=x[i-1]
            E+=s*s
    return E
def energy_np(x):
    tot=0
    for d in range(1,N+1):
        cs=np.cumsum(x[d-1::d])
        tot+=int(np.sum(cs*cs))
    return tot
lb=sum(-(-(N//d)//2) for d in range(1,N+1))
print("lower bound", lb, "score", 10**9//lb)
# candidates
x=np.array([(-1)**i for i in range(N)])  # alternating
print("alternating",energy_np(x))
# thue morse 0-indexed
tm=np.array([1 if bin(i).count('1')%2==0 else -1 for i in range(N)])
print("TM",energy_np(tm),energy_np(-tm))
pd=np.array([1 if i%2==0 else -1 for i in range(N)])  # placeholder
v2=np.array([1 if (i and (i&(-i)).bit_length()%2==1) else -1 for i in range(N)])
print("v2",energy_np(v2))
# rudin shapiro
def rs(n):
    a=[1];b=[1]
    while len(a)<n:
        a2=a+[b[i] for i in range(len(b))]
        b2=a+[-b[i] for i in range(len(b))]
        a,b=a2,b2
    return np.array(a[:n])
r=rs(N)
print("RS",energy_np(r),energy_np(-r))
# random
rng=np.random.default_rng(0)
print("random",energy_np(rng.choice([-1,1],N)))
