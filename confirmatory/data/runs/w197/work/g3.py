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
def v2(n):
    k=0
    while n%2==0: n//=2; k+=1
    return k
def level_greedy(seed=0, wt=None):
    rnd=random.Random(seed)
    x=[0]*(N+1)
    pref=[None]*(N+1)
    for d in range(1,N+1): pref[d]=[0]*(N//d+1)
    maxk=max(v2(n) for n in range(1,N+1))
    for k in range(maxk,-1,-1):
        ns=[n for n in range(1,N+1) if v2(n)==k]
        rnd.shuffle(ns)
        for n in ns:
            tot=0.0
            for d in divs[n]:
                if v2(d)!=k: continue
                j=n//d
                w = 1.0 if wt is None else wt(d)
                tot += w*pref[d][j-1]
            if tot>0: x[n]=-1
            elif tot<0: x[n]=1
            else: x[n]=rnd.choice([1,-1])
            for d in divs[n]:
                j=n//d
                pref[d][j]=pref[d][j-1]+x[n]
    return x
best=None
for s in range(30):
    x=level_greedy(s); e=energy(x)
    if best is None or e<best[0]: best=(e,x)
print("level greedy best:",best[0])
open('/tmp/lg.txt','w').write(''.join('+' if v>0 else '-' for v in best[1][1:]))
