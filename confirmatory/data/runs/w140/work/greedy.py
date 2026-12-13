import random, math
N=650
def energy(x):
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; e+=t*t
    return e
LB=sum(-(-(N//d)//2) for d in range(1,N+1))
print("LB",LB)
# edges (a,b): d=b-a, a/d odd, b<=N ; weight approx 4*(M_d - b/d + 1)
incoming=[[] for _ in range(N+1)]
edges=[]
for d in range(1,N+1):
    M=N//d
    for i in range(1,M//2+1):
        a=(2*i-1)*d; b=2*i*d
        w=4*(M-2*i+1)
        edges.append((a,b,w)); incoming[b].append((a,w))
print("edges",len(edges),"total weight",sum(w for a,b,w in edges))
def v2(n):
    v=0
    while n%2==0: n//=2; v+=1
    return v
order=sorted(range(1,N+1), key=lambda m:(v2(m),m))
def greedy(seed=None, rnd=None):
    x=[0]*(N+1)
    for m in order:
        s=0
        for a,w in incoming[m]:
            s+=w*x[a]
        if s==0:
            x[m]= 1 if rnd is None else rnd.choice([1,-1])
        else:
            x[m]= -1 if s>0 else 1
    return x[1:]
rnd=random.Random(5)
best=None
for trial in range(20):
    x=greedy(rnd=rnd)
    e=energy(x)
    if best is None or e<best[0]: best=(e,x)
print("greedy best E",best[0])
# deterministic (s=0 -> +1)
x=greedy()
print("greedy det E",energy(x))
open('sol_greedy.txt','w').write(''.join('+' if v>0 else '-' for v in best[1])+'\n')
print(''.join('+' if v>0 else '-' for v in best[1])[:80])
