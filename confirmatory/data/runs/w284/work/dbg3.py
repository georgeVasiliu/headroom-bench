import random
def S(a,m): return a[m] if 0<=m<len(a) else 0
for N in [6,8,9,12]:
  bad=0
  for trial in range(50):
    a=[random.choice([1,-1]) for _ in range(N)]
    C=[0]*N
    for k in range(1,N): C[k]=sum(a[i]*a[i+k] for i in range(N-k))
    D=[0]*(2*N-1)
    for t in range(2*N-1): D[t]=sum(S(a,m)*S(a,t-m) for m in range(N))
    V0=[sum(C[k]*(S(a,i-k)+S(a,i+k)) for k in range(1,N)) for i in range(N)]
    W0=[sum((S(a,i-k)+S(a,i+k))**2 for k in range(1,N)) for i in range(N)]
    j=random.randrange(N); sj=a[j]
    b=a[:]; b[j]=-sj
    C2=[0]*N
    for k in range(1,N): C2[k]=sum(b[i]*b[i+k] for i in range(N-k))
    V1=[sum(C2[k]*(S(b,i-k)+S(b,i+k)) for k in range(1,N)) for i in range(N)]
    W1=[sum((S(b,i-k)+S(b,i+k))**2 for k in range(1,N)) for i in range(N)]
    for i in range(N):
        if i==j: continue
        d=abs(i-j)
        cand = V0[i] - 2*sj*C[d] - 4*sj*(C[d]+D[i+j]) + 8*S(a,i) + 4*(S(a,i)+S(a,2*j-i))
        candW = W0[i] - 4*sj*S(a,2*i-j)
        if cand!=V1[i] or candW!=W1[i]:
            bad+=1
            print("N",N,"i",i,"j",j,"Vcand",cand,"Vtrue",V1[i],"Wcand",candW,"Wtrue",W1[i])
            break
  print("N",N,"bad",bad)
