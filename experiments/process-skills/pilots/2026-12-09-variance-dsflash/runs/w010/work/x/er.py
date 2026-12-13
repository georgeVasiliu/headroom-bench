import itertools, sys
# GF(8) = F2[x]/(x^3+x+1)
def mul(a,b):
    r=0
    for i in range(3):
        if (b>>i)&1: r^=a<<i
    # reduce
    for i in range(5,2,-1):
        if (r>>i)&1: r ^= (0b1011)<<(i-3)
    return r&7
def add(a,b): return a^b
q=8
pts=[]
for v in itertools.product(range(q),repeat=3):
    if any(v):
        # normalize: first nonzero ->1
        for i in range(3):
            if v[i]:
                inv=None
                for z in range(1,8):
                    if mul(v[i],z)==1: inv=z
                pts.append(tuple(mul(x,inv) for x in v))
                break
pts=sorted(set(pts))
print(len(pts))
def dot(u,v):
    s=0
    for i in range(3): s=add(s,mul(u[i],v[i]))
    return s
E=set()
for i in range(len(pts)):
    for j in range(i+1,len(pts)):
        if dot(pts[i],pts[j])==0:
            E.add((i,j))
print("edges",len(E))
with open('er8.txt','w') as f:
    for u,v in sorted(E): f.write("%d %d\n"%(u,v))
