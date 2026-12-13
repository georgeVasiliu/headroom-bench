import random
N=178
a=[random.choice([1,-1]) for _ in range(N)]
def E(a):
    s=0
    for k in range(1,N):
        c=sum(a[i]*a[i+k] for i in range(N-k)); s+=c*c
    return s
C=[0]*N
for k in range(1,N): C[k]=sum(a[i]*a[i+k] for i in range(N-k))
for trial in range(5):
    i=random.randrange(N); ai=a[i]
    d=0
    for k in range(1,N):
        t=0
        if i-k>=0: t+=a[i-k]
        if i+k<N: t+=a[i+k]
        dk=-2*ai*t
        d+=2*C[k]*dk+dk*dk
    b=a[:]; b[i]=-ai
    print(d, E(b)-E(a))
