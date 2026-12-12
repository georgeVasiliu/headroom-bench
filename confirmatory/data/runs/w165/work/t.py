N=650
def E(x):
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]
            e+=t*t
    return e
alt=[0]+[1 if i%2==1 else -1 for i in range(1,N+1)]
print("alt",E(alt))
# liouville
lam=[0]*(N+1)
spf=list(range(N+1))
for i in range(2,N+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
om=[0]*(N+1)
for i in range(2,N+1):
    om[i]=om[i//spf[i]]+1
li=[0]+[1 if om[i]%2==0 else -1 for i in range(1,N+1)]
print("liouville",E(li))
# mobius
mu=[1]*(N+1)
for i in range(2,N+1):
    pass
def mob(n):
    r=1;m=n
    for p in range(2,int(n**0.5)+1):
        if m%p==0:
            m//=p
            if m%p==0: return 0
            r=-r
    if m>1: r=-r
    return r
mo=[0]+[mob(i) for i in range(1,N+1)]
print("mobius",E(mo), sum(1 for i in range(1,N+1) if mo[i]==0))
# lower bound sum of parity minima
lb=sum(( (N//d)+1)//2 for d in range(1,N+1))
print("parityLB",lb)
print("randEstimate", sum((N//d)*(N//d+1)//2 for d in range(1,N+1))/2)
