N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; E+=t*t
    return E
def F(z):
    # z list, 1-indexed as z[i-1]
    L=len(z); e=0; t2=1
    while t2<=L:
        t=0
        for i in range(t2,L+1,t2):
            t+=z[i-1]; e+=t*t
        t2*=2
    return e
import random
random.seed(5)
x=[random.choice([1,-1]) for _ in range(N)]
E=energy(x)
S=0
for q in range(1,N+1,2):
    z=[x[q*i-1] for i in range(1,N//q+1)]
    S+=F(z)
print("decomp check:",E,S)
# build F-optimal ideal sequence
def ideal(L, signs=None):
    # returns list length L minimizing F
    if L==0: return []
    if L==1: return [1]
    e=ideal(L//2)
    z=[0]*L
    for i in range(L//2):
        z[2*i]=e[i]; z[2*i+1]=-e[i]
    if L%2==1: z[L-1]=1
    return z
for L in [8,16,32]:
    z=ideal(L); print(L,"F=",F(z),"minF should be",L)
I=ideal(N)
print("ideal650 energy",energy(I))
print("".join('+' if v>0 else '-' for v in I[:64]))
