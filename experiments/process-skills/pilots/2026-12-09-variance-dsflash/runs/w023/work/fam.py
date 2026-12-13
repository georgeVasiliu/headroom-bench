N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; tot+=t*t
    return tot
def s2(n): return bin(n).count('1')
seqs={}
seqs['thue']=[0]+[1 if s2(n)%2==0 else -1 for n in range(1,N+1)]
# rudin-shapiro
a=[0]*(N+1); b=[0]*(N+1); a[0]=1
r=[0]*(N+1); r[0]=1
# paperfolding
pf=[0]*(N+1)
def v2(n):
    c=0
    while n%2==0: n//=2; c+=1
    return c
seqs['paperfold']=[0]+[1 if (v2(2*n+2)%2==0) else -1 for n in range(1,N+1)]
# rudin shapiro via recursion
rs=[0]*(N+1); rs[1]=1
for n in range(2,N+1):
    if n%2==0: rs[n]=rs[n//2]
    else: rs[n]= (-1)**((n-1)//2) * rs[(n-1)//2]
seqs['rudin']=rs
for k,v in seqs.items():
    print(k, E(v), max(abs(sum(v[1:m+1])) for m in range(1,N+1)))
# greedy sequential
x=[0]*(N+1)
for i in range(1,N+1):
    best=None
    for c in (1,-1):
        x[i]=c
        # compute partial energy involving i
        e=0
        for d in range(1,i+1):
            if i%d: continue
            t=0
            for k in range(d,i+1,d): t+=x[k]
            e+=t*t
        if best is None or e<best[0]: best=(e,c)
    x[i]=best[1]
print('greedy',E(x))
