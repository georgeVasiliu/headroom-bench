import itertools,random
def C(a,k): return sum(a[i]*a[i+k] for i in range(len(a)-k))
def energy(a):
    return sum(C(a,k)**2 for k in range(1,len(a)))
for N in [6,8,10]:
    cntodd=0;cnteven=0
    for a in itertools.product([1,-1],repeat=N):
        if all(C(a,k)==0 for k in [1,3,5][: (N-1)//2]): cntodd+=1
        if all(C(a,k)==0 for k in range(2,N,2)): cnteven+=1
    print(N,cntodd,cnteven)
b=(1,1,1,1,1,-1,-1,1,1,-1,1,-1,1)
print([C(b,k) for k in range(1,13)])
