import math
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d-1,N,d):
            t+=x[i];E+=t*t
    return E
def popcount(n): return bin(n).count('1')
cands={}
cands['thue']=[1 if popcount(i)%2==0 else -1 for i in range(N)]
# paperfolding: ((n & -n) ... ) paperfolding seq: 1,1,1,-1,1,1,-1,-1,...
def paper():
    r=[]
    for n in range(1,N+1):
        # regular paperfolding: f(n)=(-1)^{number of 1s in binary of ... } use v2 of n? 
        k=0;m=n
        while m%2==0: m//=2;k+=1
        # folding: t(n)=1 if (n>>k) &3 ==1 else -1 where k=v2(n)
        r.append(1 if ((m>>1)&1)==0 else -1)
    return r
cands['paper']=paper()
# Rudin-Shapiro
def rudin():
    r=[]
    for n in range(0,N):
        a=b=0
        m=n
        # count occurrences of '11' in binary
        s=bin(n)[2:]
        a=s.count('11')
        r.append(1 if a%2==0 else -1)
    return r
cands['rudin']=rudin()
for a in [0.6180339887498949, 0.41421356237309503, 0.3819660112501051, 0.7071067811865476, 1/math.sqrt(2)]:
    cands['sturm%f'%a]=[1 if math.floor(i*a)%2==0 else -1 for i in range(N)]
# v2 parity: x_n = (-1)^{v2(n)}
cands['v2']=[1 if (lambda n:(n & -n).bit_length()-1)(i+1)%2==0 else -1 for i in range(N)]
# x_n = (-1)^{n - v2}
cands['n-v2']=[1 if (((i+1)-(lambda n:(n & -n).bit_length()-1)(i+1))%2)==0 else -1 for i in range(N)]
# Legendre mod primes
def leg(n,p):
    if n%p==0: return 1
    return 1 if pow(n%p,(p-1)//2,p)==1 else -1
for p in [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199]:
    cands['leg%d'%p]=[leg(i+1,p) for i in range(N)]
best=[]
for k,v in cands.items():
    best.append((energy(v),k))
best.sort()
for e,k in best[:20]: print(e,k)
