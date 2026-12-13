import itertools, sys

def counts(A):
    n=len(A)
    S=set(); P=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            S.add(ai+A[j]); P.add(ai*A[j])
    return len(S),len(P)

def sc(A):
    s,p=counts(A); return 10100-s-p,s,p

# AP family
best=None
for a in range(1,60):
    for d in range(1,12):
        A=[a+d*i for i in range(100)]
        if A[-1]>10**9: continue
        x,s,p=sc(A)
        if best is None or x>best[0]: best=(x,s,p,a,d)
print("AP best",best)
# m*2^i family
best=None
for M in [list(range(1,11)), list(range(1,20,2)), [1,2,3,4,5,6,7,8,9,16], list(range(1,101,10))]:
    A=sorted({m*(2**i) for m in M for i in range(10) if m*(2**i)<=10**9})
    if len(A)!=100: 
        print("size",len(A),M[:3]); continue
    x,s,p=sc(A)
    if best is None or x>best[0]: best=(x,s,p,M)
print("coset best",best)
