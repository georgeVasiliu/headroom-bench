from itertools import product
def iscostas(p):
    n=len(p); s=set()
    for i in range(n):
        for j in range(i+1,n):
            d=(j-i,p[j]-p[i])
            if d in s: return False
            s.add(d)
    return True
def primroots(p):
    def order(g):
        x,k=g,1
        while x!=1: x=x*g%p; k+=1
        return k
    return [g for g in range(2,p) if order(g)==p-1]
out=[]
def add(p,name):
    n=len(p)
    if len(set(p))==n and min(p)>=1 and max(p)<=n and iscostas(p):
        out.append((name,p))
for p in (29,31):
    n=p-1
    for g in primroots(p):
        # W1
        for c in range(p-1):
            q=[pow(g,(i+c)%(p-1),p) for i in range(n)]
            add(q,'W1_%d_%d_%d'%(p,g,c))
        # W2
        for c in range(p-1):
            vals=[]
            ok=True
            for i in range(n):
                t=(pow(g,(i+c)%(p-1),p)-1)%p
                if t==0: ok=False;break
                vals.append(pow(t,p-2,p))
            if ok and len(set(vals))==n:
                add(vals,'W2_%d_%d_%d'%(p,g,c))
# Golomb G2 for q=32 using GF(32) with primitive poly x^5+x^2+1
def gf32_mul(a,b):
    r=0
    while b:
        if b&1: r^=a
        b>>=1; a<<=1
        if a&32: a^=0x25
    return r
def gf32_exp(a,k):
    r=1
    while k:
        if k&1: r=gf32_mul(r,a)
        a=gf32_mul(a,a); k>>=1
    return r
def gf32_log(t):  # discrete log base 2
    x=1
    for k in range(31):
        if x==t: return k
        x=gf32_mul(x,2)
    return None
for g in range(2,32):
    # check primitive
    if gf32_exp(g,31)!=1: continue
    if len({gf32_exp(g,k) for k in range(31)})!=31: continue
    for c in range(31):
        vals=[];ok=True
        for i in range(1,31):   # n = q-2 = 30
            t=1^gf32_exp(g,(i+c)%31)
            l=gf32_log(t)
            if l is None: ok=False;break
            vals.append(l+1)
        if ok and len(set(vals))==30 and min(vals)==1 and max(vals)==30:
            add(vals,'G2_32_%d_%d'%(g,c))
print(len(out))
seen={}
for name,p in out:
    seen.setdefault(tuple(p),name)
print("unique",len(seen))
with open('seeds30.txt','w') as f:
    for p,name in seen.items():
        f.write(' '.join(map(str,p))+'\n')
