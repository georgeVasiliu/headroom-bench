import itertools
N=178
p=179
chi=[0]*p
for x in range(1,p): chi[x*x%p]=1
for x in range(1,p):
    if chi[x]==0: chi[x]=-1
# chi now +1/-1 for 1..p-1
base=[chi[i] for i in range(1,p)]  # length 178
def energy(a):
    E=0
    n=len(a)
    for k in range(1,n):
        c=0
        for i in range(n-k): c+=a[i]*a[i+k]
        E+=c*c
    return E
best=None
for r in range(N):
    a=base[r:]+base[:r]
    E=energy(a)
    if best is None or E<best[0]: best=(E,r,a)
print("best rotation", best[0], best[1], "MF", 15842/best[0])
# also with zero replaced
b2=[chi[i] for i in range(0,p)]  # includes chi(0)=0 -> replace with 1
for z in (1,-1):
    a2=[z if x==0 else x for x in b2]
    print("incl zero",z,energy(a2[:178]), energy(a2[1:]))
