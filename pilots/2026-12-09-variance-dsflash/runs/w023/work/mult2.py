import random
N=650
spf=list(range(N+1))
for i in range(2,int(N**0.5)+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
primes=[p for p in range(2,N+1) if spf[p]==p]
W=[0]+[N//m for m in range(1,N+1)]
def build(signs):
    x=[0]*(N+1); x[1]=1
    for n in range(2,N+1):
        p=spf[n]; x[n]=x[n//p]*signs[p]
    return x
def energy(x):
    S=0; E=0
    for m in range(1,N+1):
        S+=x[m]; E+=W[m]*S*S
    return E
best=None;bestE=10**18
random.seed(1)
for trial in range(30):
    signs={p:random.choice((1,-1)) for p in primes}
    x=build(signs); cur=energy(x)
    improved=True
    while improved:
        improved=False
        order=primes[:]; random.shuffle(order)
        for p in order:
            signs[p]=-signs[p]; x=build(signs); e=energy(x)
            if e<cur: cur=e; improved=True
            else: signs[p]=-signs[p]
    if cur<bestE: bestE=cur; best=dict(signs); print('trial',trial,'E',cur)
x=build(best); S=0; vals=[]
for m in range(1,N+1):
    S+=x[m]; vals.append(S)
print('bestE',bestE,'max|S|',max(abs(v) for v in vals),'sumS2',sum(v*v for v in vals))
print(''.join('+' if x[i]>0 else '-' for i in range(1,N+1)))
open('/work/mult_best.txt','w').write(''.join('+' if x[i]>0 else '-' for i in range(1,N+1))+'\n')
print('signs2',best[2],'signs3',best[3],'signs5',best[5],'signs7',best[7])
