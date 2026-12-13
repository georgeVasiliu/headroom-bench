import math, random
N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            tot+=t*t
    return tot
def seq(alpha):
    return [1 if (n*alpha)%1.0<0.5 else -1 for n in range(1,N+1)]
best=None
for a in [0.6180339887,0.4142135624,0.6931471806,0.3819660113,0.7548776662,0.3027756377,1/math.sqrt(2),math.pi-3]:
    e=E(seq(a)); print(round(a,6),e)
    if best is None or e<best[0]: best=(e,a)
random.seed(0)
for _ in range(200):
    a=random.random()
    e=E(seq(a))
    if e<best[0]: best=(e,a); print('new best',e,a)
print('BEST',best)
