import random, math
N=650
def E(x):
    x=[0]+x
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; e+=t*t
    return e
def show(name,x):
    print(name, E(x))

random.seed(1)
show("random", [random.choice([1,-1]) for _ in range(N)])
# Thue-Morse
show("thuemorse", [1 if bin(i).count('1')%2==0 else -1 for i in range(N)])
# Rudin-Shapiro
def rs(n):
    a=[1]
    while len(a)<n:
        a=a+[a[i] for i in range(len(a))]
        # proper RS: use paperfolding
    return a
# paperfolding
def paper(n):
    s=[1]
    for k in range(1,20):
        s = s+[1]+[ -v for v in s[::-1]] if False else s
    return s
# Rudin-Shapiro via 4-state
def rudin_shapiro(n):
    out=[]
    a,b=1,1
    for i in range(n):
        out.append(a)
        # from (a_i,b_i) to next
        if i%2==0:
            a,b=a,a
        else:
            pass
    return out
def rs2(n):
    # standard: e_i = (-1)^{number of '11' in binary expansion of i}
    return [1 if (bin(i).count('11')%2==0) else -1 for i in range(n)]
show("rs", rs2(N))
# (-1)^v2
def v2(i):
    c=0
    while i%2==0:
        i//=2; c+=1
    return c
show("v2", [(-1)**v2(i) for i in range(1,N+1)])
# legendre symbol mod p for p ~ 650
def leg(p):
    out=[]
    for i in range(1,N+1):
        r=i%p
        if r==0: out.append(1)
        else:
            out.append(1 if pow(r,(p-1)//2,p)==1 else -1)
    return out
for p in [647,653,641,643]:
    if all(pow(a,(p-1)//2,p) in (1,p-1) for a in range(2,20)):
        show("leg%d"%p, leg(p))
