import random
N=650
def E(x):
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; e+=t*t
    return e
KS=list(range(1,61))
base=[[0]*(N+1) for _ in KS]
for j,k in enumerate(KS):
    for i in range(1,N+1): base[j][i]=(i//k)%2
def build(sel):
    x=[0]*(N+1)
    for i in range(1,N+1):
        s=0
        for j in sel: s+=base[j][i]
        x[i]=1 if s%2==0 else -1
    return x
best=None
cur=set()
improved=True
while improved:
    improved=False
    for j in range(len(KS)):
        for act in (1,0):
            if act==1 and j in cur: continue
            if act==0 and j not in cur: continue
            s2 = (cur-{j}) if act==0 else (cur|{j})
            x=build(s2); e=E(x)
            if best is None or e<best[0]:
                best=(e,s2); improved=True
    cur=set(best[1])
print(best[0], sorted(KS[j] for j in best[1]))
x=build(best[1])
open('seed1.txt','w').write(''.join('+' if v>0 else '-' for v in x[1:]))
