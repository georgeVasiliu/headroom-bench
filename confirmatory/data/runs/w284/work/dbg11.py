import random
def S(a,m): return a[m] if 0<=m<len(a) else 0
bad=0; tot=0
for N in [3,4,5,7,8,11,13,20,25]:
  for trial in range(60):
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
    for k in range(1,N): C2[k]=sum(b[i2]*b[i2+k] for i2 in range(N-k))
    V1=[sum(C2[k]*(S(b,i-k)+S(b,i+k)) for k in range(1,N)) for i in range(N)]
    W1=[sum((S(b,i-k)+S(b,i+k))**2 for k in range(1,N)) for i in range(N)]
    for i in range(N):
        if i==j: continue
        d=abs(i-j)
        cand = V0[i] - 4*sj*C[d] - 2*sj*D[i+j] + 8*S(a,i) + 4*S(a,2*j-i)
        candW = W0[i] - 4*sj*S(a,2*i-j)
        tot+=1
        if cand!=V1[i] or candW!=W1[i]:
            bad+=1
            if bad<8: print("bad",N,i,j,"V",cand,V1[i],"W",candW,W1[i])
print("tot",tot,"bad",bad)
