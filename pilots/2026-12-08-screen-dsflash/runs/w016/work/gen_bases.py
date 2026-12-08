import itertools, sys
N=31  # prime
def gen_W1(p,g,c):
    f=[]
    x=pow(g,c,p)
    for i in range(1,p):
        f.append(pow(g,(i-1+c),p))  # values in 1..p-1
    return f
def costas(p):
    s=set()
    n=len(p)
    for i in range(n):
        for j in range(i+1,n):
            s.add((j-i,p[j]-p[i]))
    return len(s)==n*(n-1)//2
def primitive_roots(p):
    from math import gcd
    res=[]
    for g in range(2,p):
        seen=set(); x=1
        for k in range(p-1):
            x=x*g%p; seen.add(x)
        if len(seen)==p-1: res.append(g)
    return res
p=31
roots=primitive_roots(p)
print("roots",roots)
bases=set()
for g in roots:
    for c in range(p-1):
        f=tuple(gen_W1(p,g,c))
        if costas(f):
            bases.add(f)
print("num order-30 costas from W1:",len(bases))
with open('/work/bases30.txt','w') as fh:
    for b in sorted(bases):
        fh.write(' '.join(map(str,b))+'\n')
# also order 29 (G2: p=31)
def gen_G2(p,h,c):
    f=[]
    for i in range(1,p-1):
        f.append(pow(h,(i-1+c),p))
    # G2: f(i)=h^{i-1+c} mod p for i=1..p-2, with the values... need proper def
    return f
print("done")
