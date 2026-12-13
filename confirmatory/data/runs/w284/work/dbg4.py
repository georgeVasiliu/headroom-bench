import random
def S(a,m): return a[m] if 0<=m<len(a) else 0
for N in [4,6,8,9,12]:
  bad=0
  for trial in range(100):
    a=[random.choice([1,-1]) for _ in range(N)]
    C=[0]*N
    for k in range(1,N): C[k]=sum(a[i]*a[i+k] for i in range(N-k))
    D=[0]*(2*N-1)
    for t in range(2*N-1): D[t]=sum(S(a,m)*S(a,t-m) for m in range(N))
    V0=[sum(C[k]*(S(a,i-k)+S(a,i+k)) for k in range(1,N)) for i in range(N)]
    j=random.randrange(N); sj=a[j]
    b=a[:]; b[j]=-sj
    C2=[0]*N
    for k in range(1,N): C2[k]=sum(b[i]*b[i+k] for i in range(N-k))
    V1=[sum(C2[k]*(S(b,i-k)+S(b,i+k)) for k in range(1,N)) for i in range(N)]
    for i in range(N):
        if i==j: continue
        d=abs(i-j)
        cand = V0[i] - 4*sj*C[d] - 2*sj*D[i+j] + 10*S(a,i) + 4*S(a,2*j-i)
        if cand!=V1[i]:
            bad+=1
            print("N",N,"i",i,"j",j,"cand",cand,"true",V1[i]); break
  print("N",N,"bad",bad)
