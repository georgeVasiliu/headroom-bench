import random
def S(a,m): return a[m] if 0<=m<len(a) else 0
random.seed(3)
for N in [7,10]:
  for trial in range(5):
    a=[random.choice([1,-1]) for _ in range(N)]
    C=[0]*N
    for k in range(1,N): C[k]=sum(a[i]*a[i+k] for i in range(N-k))
    D=[0]*(2*N-1)
    for t in range(2*N-1): D[t]=sum(S(a,m)*S(a,t-m) for m in range(N))
    i=random.randrange(N); j=random.randrange(N)
    if i==j: continue
    d=abs(i-j); sj=a[j]
    A=sum((S(a,j-k)+S(a,j+k))*(S(a,i-k)+S(a,i+k)) for k in range(1,N))
    pred=C[d]+D[i+j]-3*S(a,i)*sj
    print("N",N,"i",i,"j",j,"A",A,"pred",pred,"diff",A-pred, "C_d",C[d],"D",D[i+j])
