import itertools
def energy(x):
    N=len(x); E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; E+=t*t
    return E
for N in range(2,19):
    best=10**9; bx=None
    for bits in range(1<<N):
        x=[1 if (bits>>i)&1 else -1 for i in range(N)]
        if x[0]==-1: continue  # symmetry
        e=energy(x)
        if e<best: best=e; bx=x
    LB=sum(-(-(N//d)//2) for d in range(1,N+1))
    print(N,best,"LB",LB,"".join('+' if v>0 else '-' for v in bx))
