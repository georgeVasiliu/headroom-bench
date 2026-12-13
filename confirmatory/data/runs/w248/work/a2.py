import numpy as np
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        s=0
        for i in range(d,N+1,d):
            s+=int(x[i-1]); E+=s*s
    return E
print('sum m =',sum((N//d)*((N//d)+1)//2 for d in range(1,N+1)))
rng=np.random.default_rng(1)
for k in range(5):
    x=rng.choice([-1,1],N)
    print(energy(x))
