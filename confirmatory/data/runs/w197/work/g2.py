import random
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
divs=[[] for _ in range(N+1)]
for d in range(1,N+1):
    for m in range(d,N+1,d): divs[m].append(d)
def greedy(seed=0,wf=None):
    rnd=random.Random(seed)
    x=[0]*(N+1)
    pref=[None]*(N+1)
    for d in range(1,N+1): pref[d]=[0]*(N//d+1)
    for n in range(1,N+1):
        tot=0.0
        for d in divs[n]:
            j=n//d
            tot += (1.0 if wf is None else wf(d,n))*pref[d][j-1]
        if tot>0: x[n]=-1
        elif tot<0: x[n]=1
        else: x[n]=rnd.choice([1,-1])
        for d in divs[n]:
            j=n//d; pref[d][j]=pref[d][j-1]+x[n]
    return x
best=None
for s in range(40):
    x=greedy(s); e=energy(x)
    if best is None or e<best[0]: best=(e,x)
print("greedy best:",best[0])
open('/work/greedy.txt','w').write(''.join('+' if v>0 else '-' for v in best[1][1:]))
