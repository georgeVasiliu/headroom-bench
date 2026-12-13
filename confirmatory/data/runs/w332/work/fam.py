import numpy as np, math
N=650
def energy(x):
    E=0
    for d in range(1,len(x)+1):
        y=x[d-1::d]; c=np.cumsum(y); E+=int((c.astype(np.int64)**2).sum())
    return E
def I(a):  # interleave a, -a
    n=len(a); r=np.zeros(2*n,dtype=np.int64)
    r[0::2]=a; r[1::2]=-a; return r
# recursive
a=np.array([1]); seqs=[]
while len(a)<N:
    seqs.append(len(a)); a=I(a)
print("len",len(a))
x=a[:N]
print("recursive I E=",energy(x))
# full build to exactly 650 by partial interleave
def build(target, base=np.array([1])):
    # smallest a with len>=target
    a=base.copy()
    while len(a)<target: a=I(a)
    return a[:target]
print("E=",energy(build(650)))
# variants: random signs s at each level
rng=np.random.default_rng(0)
def build_rand(target):
    a=np.array([1])
    while len(a)<target:
        s=rng.choice([-1,1],len(a))
        b=a*s; n=len(b); r=np.zeros(2*n,dtype=np.int64); r[0::2]=b; r[1::2]=-b; a=r
    return a[:target]
best=None
for t in range(200):
    x=build_rand(N); e=energy(x)
    if best is None or e<best[0]: best=(e,x.copy())
print("rand-signs best E",best[0])
# thue morse, rudin-shapiro, paperfolding
i=np.arange(1,N+1)
def s2(n): return bin(n).count('1')
tm=np.array([1 if s2(v)%2==0 else -1 for v in i])
print("thue-morse",energy(tm))
# rudin-shapiro
def rs(n):
    # e_n = number of '11' in binary of n
    b=bin(n)[2:]; return (-1)**b.count('11')
rsq=np.array([rs(v) for v in i])
print("rudin-shapiro",energy(rsq))
# paperfolding
def pf(n):
    # regular paperfolding: f(n)=(-1)^{?} for n>=1: value of bit
    # use: p(n) = +1 if the least significant 1 bit... 
    k=0
    while n%2==0: n//=2; k+=1
    return 1 if n%4==1 else -1
pfq=np.array([pf(v) for v in i])
print("paperfolding",energy(pfq))
# liouville
def liou(n):
    c=0; d=2
    m=n
    while d*d<=m:
        while m%d==0: m//=d; c+=1
        d+=1
    if m>1: c+=1
    return (-1)**c
print("liouville",energy(np.array([liou(v) for v in i])))
