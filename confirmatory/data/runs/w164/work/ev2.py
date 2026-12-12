import itertools
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
def hier(B=4, pat=(1,-1,-1,1), depth=10):
    x=[0]*(N+1)
    for i in range(1,N+1):
        v=1; k=i
        for _ in range(depth):
            v*= pat[(k-1)%B]
            k=(k+B-1)//B
            if k==0: break
        x[i]=v
    return x
for B,pat in [(2,(1,-1)),(4,(1,-1,-1,1)),(4,(1,-1,1,-1)),(2,(1,1)),(3,(1,-1,1)),(4,(1,1,-1,-1))]:
    x=hier(B,pat)
    E=energy(x)
    print(B,pat,E,10**9//E)
