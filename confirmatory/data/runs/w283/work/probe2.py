import math
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            E+=t*t
    return E
def beatty(al,off=0.0):
    return [1 if int(math.floor(i*al+off))%2==0 else -1 for i in range(1,N+1)]
best=(10**18,None)
al=0.01
while al<4.0:
    E=energy(beatty(al))
    if E<best[0]: best=(E,al)
    al+=0.001
print("best scan",best)
# refine
b=best[1]
al=b-0.002
while al<b+0.002:
    for off in [0,0.25,0.5,0.75]:
        E=energy(beatty(al,off))
        if E<best[0]: best=(E,al,off)
    al+=0.00002
print("refined",best)
