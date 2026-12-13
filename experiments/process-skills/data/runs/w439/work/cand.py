import math, random
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            E+=t*t
    return E
def show(name,x):
    print(name, energy(x), len(x))
# alternating
show("alt",[(-1)**(i) for i in range(N)])
# thue-morse: (-1)^{popcount}
def v2(i):
    c=0
    while i%2==0: i//=2; c+=1
    return c
show("v2",[(-1)**v2(i) for i in range(1,N+1)])
show("v2shift",[(-1)**(v2(i)) for i in range(1,N+1)])
show("tm",[(-1)**bin(i).count('1') for i in range(1,N+1)])
show("liouville", None) if False else None
def liou(n):
    c=0
    i=2
    m=n
    while i*i<=m:
        while m%i==0:
            m//=i; c+=1
        i+=1
    if m>1: c+=1
    return (-1)**c
show("liouville",[liou(i) for i in range(1,N+1)])
for alpha in [0.6180339887, 0.4142135, 0.381966, 0.1,0.3]:
    show("rot%.4f"%alpha,[1 if math.floor((i)*alpha)%2==0 else -1 for i in range(1,N+1)])
random.seed(1)
print("rand", energy([random.choice([1,-1]) for _ in range(N)]))
