import random
def stats(a):
    N=len(a)
    C=[0]*N
    for k in range(1,N): C[k]=sum(a[i]*a[i+k] for i in range(N-k))
    E=sum(c*c for c in C)
    G=[0]*(2*N-1)
    for p in range(N):
        for q in range(N): G[p+q]+=a[p]*a[q]
    T=[]
    for j in range(N):
        t=0
        for k in range(1,N):
            u=(a[j-k] if j-k>=0 else 0)+(a[j+k] if j+k<N else 0)
            t+=C[k]*u
        T.append(t)
    D=[]
    for j in range(N):
        D.append(-4*a[j]*T[j]+4*(N-2+G[2*j]))
    return C,E,G,T,D
for trial in range(200):
    N=random.choice([5,6,7,8,9])
    a=[random.choice([1,-1]) for _ in range(N)]
    C,E,G,T,D=stats(a)
    # check D vs true
    for j in range(N):
        b=a[:]; b[j]=-b[j]
        _,E2,_,_,_=stats(b)
        assert E2-E==D[j],(N,a,j,E2-E,D[j])
    # check T update
    i=random.randrange(N)
    Ai=a[i]
    d=[0]*N
    for k in range(1,N):
        d[k]=-2*Ai*((a[i-k] if i-k>=0 else 0)+(a[i+k] if i+k<N else 0))
    b=a[:]; b[i]=-b[i]
    C2,E2,G2,T2,D2=stats(b)
    Tn=[]
    for j in range(N):
        Cij=C[abs(i-j)] if i!=j else 0
        dd=d[abs(i-j)] if i!=j else 0
        dT=-8*Ai*Cij-4*Ai*G[i+j]+8*a[j]-4*Ai*dd
        Tn.append(T[j]+dT)
    assert Tn==T2,(N,a,i,Tn,T2)
    # check G update
    Gn=G[:]
    for m in range(2*N-1):
        v=G[m]
        if 0<=m-i<N: v-=4*Ai*a[m-i]
        if m==2*i: v+=4
        Gn[m]=v
    assert Gn==G2,(N,a,i)
print("all ok")
