N=650
w=[0]*(N+1)
for k in range(1,N+1): w[k]=N//k
def Efull(x):
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; e+=t*t
    return e
# primes
isp=[True]*(N+1); isp[0]=isp[1]=False
pr=[]
for i in range(2,N+1):
    if isp[i]:
        pr.append(i)
        for j in range(i*i,N+1,i): isp[j]=False
print("num primes",len(pr))
spf=list(range(N+1))
for i in range(2,N+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
def build(signs):
    # f completely multiplicative, signs[p]
    f=[0]*(N+1); f[1]=1
    for n in range(2,N+1):
        p=spf[n]
        f[n]=f[n//p]*signs[p]
    return f
def Ecm(signs):
    f=build(signs)
    L=0; e=0
    for k in range(1,N+1):
        L+=f[k]; e+=w[k]*L*L
    return e
signs={p:-1 for p in pr}
print("lambda",Ecm(signs))
# coordinate descent over primes
import random
best=Ecm(signs)
improved=True
while improved:
    improved=False
    for p in pr:
        signs[p]=-signs[p]
        v=Ecm(signs)
        if v<best:
            best=v; improved=True
        else:
            signs[p]=-signs[p]
print("cd lambda start:",best)
# random restarts
bestall=best; bestsigns=dict(signs)
for trial in range(30):
    sg={p:random.choice([-1,1]) for p in pr}
    cur=Ecm(sg); imp=True
    while imp:
        imp=False
        order=pr[:]; random.shuffle(order)
        for p in order:
            sg[p]=-sg[p]; v=Ecm(sg)
            if v<cur: cur=v; imp=True
            else: sg[p]=-sg[p]
    if cur<bestall:
        bestall=cur; bestsigns=dict(sg); print("new best",bestall)
print("best cm",bestall)
f=build(bestsigns)
print("".join('+' if f[i]==1 else '-' for i in range(1,N+1)))
print("full check",Efull(f))
