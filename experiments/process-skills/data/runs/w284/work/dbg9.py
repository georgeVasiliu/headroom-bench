import random
def S(a,m): return a[m] if 0<=m<len(a) else 0
random.seed(11)
for N in [7,10]:
  for trial in range(3):
    a=[random.choice([1,-1]) for _ in range(N)]
    C=[0]*N
    for k in range(1,N): C[k]=sum(a[i]*a[i+k] for i in range(N-k))
    D=[0]*(2*N-1)
    for t in range(2*N-1): D[t]=sum(S(a,m)*S(a,t-m) for m in range(N))
    i=random.randrange(N); j=random.randrange(N)
    if i==j: continue
    sj=a[j]; d=abs(i-j)
    b=a[:]; b[j]=-sj
    C2=[0]*N
    for k in range(1,N): C2[k]=sum(b[i2]*b[i2+k] for i2 in range(N-k))
    u=[0]*N; u2=[0]*N
    for k in range(1,N):
        u[k]=S(a,i-k)+S(a,i+k); u2[k]=S(b,i-k)+S(b,i+k)
    e=[0]*N
    for k in range(1,N): e[k]=C2[k]-C[k]
    term_a=sum(C[k]*(u2[k]-u[k]) for k in range(1,N))
    term_c=sum(e[k]*(u2[k]-u[k]) for k in range(1,N))
    term_b=sum(e[k]*u[k] for k in range(1,N))
    print("N",N,"i",i,"j",j,"d",d,"a",term_a,"pred_a",-2*sj*C[d],"c",term_c,"pred_c",4*(S(a,i)+S(a,2*j-i)),"b",term_b,"pred_b(-2sj(Cd+D-3sisj))",-2*sj*(C[d]+D[i+j]-3*S(a,i)*sj),"pred_b2",-2*sj*(C[d]+D[i+j]-4*S(a,i)*sj))
