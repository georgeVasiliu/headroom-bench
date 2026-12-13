import random
def S(a,m): return a[m] if 0<=m<len(a) else 0
random.seed(5)
bad=0
for N in [5,7,10,13]:
  for trial in range(30):
    a=[random.choice([1,-1]) for _ in range(N)]
    C=[0]*N
    for k in range(1,N): C[k]=sum(a[i]*a[i+k] for i in range(N-k))
    D=[0]*(2*N-1)
    for t in range(2*N-1): D[t]=sum(S(a,m)*S(a,t-m) for m in range(N))
    i=random.randrange(N); j=random.randrange(N)
    if i==j: continue
    d=abs(i-j)
    A=sum((S(a,j-k)+S(a,j+k))*(S(a,i-k)+S(a,i+k)) for k in range(1,N))
    pred=2*C[d]+2*D[i+j]-4*S(a,i)*a[j]
    if A!=pred:
        bad+=1
        if bad<8: print("N",N,"i",i,"j",j,"A",A,"pred",pred,"2Cd+2D",2*C[d]+2*D[i+j])
print("bad",bad)
