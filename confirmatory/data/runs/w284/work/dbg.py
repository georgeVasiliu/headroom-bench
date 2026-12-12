import random
def S(a,m):
    return a[m] if 0<=m<len(a) else 0
for N in [8,9]:
  for trial in range(3):
    a=[random.choice([1,-1]) for _ in range(N)]
    C=[0]*N
    for k in range(1,N):
        C[k]=sum(a[i]*a[i+k] for i in range(N-k))
    D=[0]*(2*N-1)
    for t in range(2*N-1):
        D[t]=sum(S(a,m)*S(a,t-m) for m in range(N))
    def V(a,C):
        return [sum(C[k]*(S(a,i-k)+S(a,i+k)) for k in range(1,N)) for i in range(N)]
    def W(a):
        return [sum((S(a,i-k)+S(a,i+k))**2 for k in range(1,N)) for i in range(N)]
    V0=V(a,C); W0=W(a)
    j=random.randrange(N)
    sj=a[j]
    b=a[:]; b[j]=-sj
    C2=[0]*N
    for k in range(1,N):
        C2[k]=sum(b[i]*b[i+k] for i in range(N-k))
    V1=V(b,C2); W1=W(b)
    # test candidate formulas
    ok=True
    for i in range(N):
        if i==j: continue
        d=abs(i-j)
        m2=2*j-i
        cand = V0[i] - 2*sj*C[d] - 4*sj*(C[d]+D[i+j]) + 8*S(a,i) + 4*(S(a,i)+S(a,m2))
        if cand!=V1[i]:
            ok=False
            print("N",N,"i",i,"j",j,"cand",cand,"true",V1[i], "diff",V1[i]-cand)
    for i in range(N):
        if i==j: continue
        candW = W0[i] - 4*sj*S(a,2*j-i)
        if candW!=W1[i]:
            print("W mismatch i",i,"cand",candW,"true",W1[i])
    print("N",N,"V ok",ok)
