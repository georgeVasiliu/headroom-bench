import random
N=178
random.seed(1)
a=[random.choice([1,-1]) for _ in range(N)]
def Ck(a,k): return sum(a[i]*a[i+k] for i in range(N-k))
C=[0]+[Ck(a,k) for k in range(1,N)]
E=sum(c*c for c in C)
j=3
# formula
T=sum((a[j-k] if j-k>=0 else 0)+(a[j+k] if j+k<N else 0) for k in range(1,N))
T2=sum(((a[j-k] if j-k>=0 else 0)+(a[j+k] if j+k<N else 0))*C[k] for k in range(1,N))
m1=min(j,N-1-j); one=abs(2*j-(N-1))
d=-4*a[j]*T2+4*(4*m1+one)
b=a[:]; b[j]=-b[j]
E2=sum(Ck(b,k)**2 for k in range(1,N))
print("delta formula",d,"actual",E2-E)
