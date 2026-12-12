N=650
def divs(n):
    return [d for d in range(1,n+1) if n%d==0]
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1];E+=t*t
    return E
def greedy(seed=0):
    import random
    rnd=random.Random(seed)
    t=[0]*(N+1)
    x=[0]*(N+1)
    for i in range(1,N+1):
        A=sum(t[d] for d in divs(i))
        if A>0: xi=-1
        elif A<0: xi=1
        else: xi=rnd.choice([1,-1])
        x[i]=xi
        for d in divs(i): t[d]+=xi
    return x[1:]
best=None
for s in range(20):
    x=greedy(s)
    e=energy(x)
    if best is None or e<best[0]: best=(e,x)
print('best greedy',best[0])
open('greedy_best.txt','w').write(''.join('+' if v>0 else '-' for v in best[1])+'\n')
