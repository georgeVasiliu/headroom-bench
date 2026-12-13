import random
N=178
def energy(a):
    n=len(a); E=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k))
        E+=c*c
    return E
# legendre
def legendre(p):
    s=[1]*p
    qr=set((i*i)%p for i in range(1,p))
    for i in range(1,p):
        s[i]=1 if i in qr else -1
    return s
p=179
L=legendre(p)
best=None
for r in range(p):
    # rotate and truncate to 178
    a=[L[(r+i)%p] for i in range(N)]
    e=energy(a)
    if best is None or e<best[0]: best=(e,r)
print("legendre179 trunc best",best)
# skew symmetric check
a=[random.choice([1,-1]) for _ in range(89)]
b=[]
for i in range(89):
    b.append(a[i]); 
for i in range(89,178):
    # 1-indexed i+1, partner 179-(i+1)=178-i  -> index 177-i
    pass
# build 0-indexed: b[i] = (-1)^(i+1) * b[177-i]
b=[0]*178
for i in range(89):
    b[i]=a[i]
for i in range(89,178):
    j=177-i
    b[i]=((-1)**(i+1))*b[j]
print(b[:4],b[-4:])
c=[0]*178
for k in range(1,178):
    c[k]=sum(b[i]*b[i+k] for i in range(178-k))
print("odd k nonzero?",[c[k] for k in range(1,12,2)])
print("E",sum(x*x for x in c),"4*E89",4*energy(a))
