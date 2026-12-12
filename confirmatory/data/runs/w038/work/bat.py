N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; tot+=t*t
    return tot
def mk(f): return [0]+[f(i) for i in range(1,N+1)]
tm=lambda i: 1 if bin(i).count('1')%2==0 else -1
def lam(n):
    c=0;m=n;p=2
    while p*p<=m:
        while m%p==0: m//=p;c+=1
        p+=1
    if m>1:c+=1
    return 1 if c%2==0 else -1
def rs(i):
    # Rudin-Shapiro +-1
    a,b=1,1
    while i:
        if i&1:
            if i&2: b=-b
            else: a=-a
        i>>=1
    return a
def mob(n):
    c=0;m=n;p=2;sq=False
    while p*p<=m:
        while m%p==0:
            m//=p;c+=1
        p+=1
    if m>1:c+=1
    # mu
    m=n;cnt=0;d=2
    while d*d<=m:
        if m%(d*d)==0: return 0
        if m%d==0: m//=d;cnt+=1
        d+=1
    if m>1:cnt+=1
    return 1 if cnt%2==0 else -1
cands={}
cands['alt']=mk(lambda i: 1 if i%2 else -1)
cands['alt_tm']=mk(lambda i: (1 if i%2 else -1)*tm(i))
cands['alt_lam']=mk(lambda i: (1 if i%2 else -1)*lam(i))
cands['tm_alt']=mk(lambda i: tm(i)*(1 if i%2 else -1))
cands['rs']=mk(rs)
cands['alt_rs']=mk(lambda i: (1 if i%2 else -1)*rs(i))
cands['alt_mu']=mk(lambda i: (1 if i%2 else -1)*(mob(i) if mob(i)!=0 else 1))
# sturmian
for a in [1.618,2.414,1.324,0.4142,3.14159]:
    cands['sturm%.3f'%a]=mk(lambda i,a=a: 1 if (i*a)%1<0.5 else -1)
# legendre
def legendre(p):
    def f(i):
        r=i%p
        if r==0: return 1
        return 1 if pow(r,(p-1)//2,p)==1 else -1
    return f
for p in [11,13,17,19,23,29]:
    L=legendre(p)
    cands['alt_leg%d'%p]=mk(lambda i,L=L:(1 if i%2 else -1)*L(i))
    cands['leg%d'%p]=mk(lambda i,L=L:L(i))
# binary weight variants
for m in [1,3,5,7]:
    cands['tm%d'%m]=mk(lambda i,m=m: 1 if bin(i*m).count('1')%2==0 else -1)
res=sorted(((E(v),k) for k,v in cands.items()))
for e,k in res: print(e,k)
