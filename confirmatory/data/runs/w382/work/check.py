import random
def build(b):
    n=len(b)  # 89
    a=[0]*(2*n)
    for p in range(n):
        a[2*p]=b[p]; a[2*p+1]=b[n-1-p]
    return a
def Cs(a):
    n=len(a); return [sum(a[i]*a[i+k] for i in range(n-k)) for k in range(1,n)]
for trial in range(5):
    b=[random.choice([1,-1]) for _ in range(89)]
    a=build(b)
    C=Cs(a)
    assert all(C[k-1]==0 for k in range(1,178,2)), "odd not zero"
    R=[sum(b[i]*b[i+m] for i in range(89-m)) for m in range(1,89)]
    ok=all(C[2*m-1]==2*R[m-1] for m in range(1,89))
    E=sum(c*c for c in C); E2=4*sum(r*r for r in R)
    print("odd zero, C_2m=2R_m:",ok,"E:",E,"4*sumR2:",E2)
