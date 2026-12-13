import random
def S(a,m): return a[m] if 0<=m<len(a) else 0
random.seed(7)
N=10
a=[random.choice([1,-1]) for _ in range(N)]
C=[0]*N
for k in range(1,N): C[k]=sum(a[i]*a[i+k] for i in range(N-k))
D=[0]*(2*N-1)
for t in range(2*N-1): D[t]=sum(S(a,m)*S(a,t-m) for m in range(N))
V0=[sum(C[k]*(S(a,i-k)+S(a,i+k)) for k in range(1,N)) for i in range(N)]
j=4; sj=a[j]
b=a[:]; b[j]=-sj
C2=[0]*N
for k in range(1,N): C2[k]=sum(b[i]*b[i+k] for i in range(N-k))
V1=[sum(C2[k]*(S(b,i-k)+S(b,i+k)) for k in range(1,N)) for i in range(N)]
print("a",a,"j",j)
for i in range(N):
    if i==j: continue
    d=abs(i-j)
    cand = V0[i] - 4*sj*C[d] - 2*sj*D[i+j] + 10*S(a,i) + 4*S(a,2*j-i)
    print(i, "diff", V1[i]-cand, "s_i",S(a,i), "s2ji",S(a,2*j-i), "d",d, "i+j",i+j)
