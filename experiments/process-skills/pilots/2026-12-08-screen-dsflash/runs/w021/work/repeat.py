def isprime(n):
    if n<2:return False
    for p in range(2,int(n**.5)+1):
        if n%p==0:return False
    return True
def chi(p):
    return [1]+[1 if pow(i,(p-1)//2,p)==1 else -1 for i in range(1,p)]
def energy(a):
    n=len(a);e=0
    for k in range(1,n):
        c=0
        for i in range(n-k):c+=a[i]*a[i+k]
        e+=c*c
    return e
best=(10**9,None)
for p in range(5,300):
    if not isprime(p):continue
    c=chi(p)
    for sh in range(p):
        base=[c[(sh+i)%p] for i in range(p)]
        a=(base*((178//p)+1))[:178]
        e=energy(a)
        if e<best[0]:best=(e,('rep',p,sh,a))
        # alternating sign
        b=[x*((-1)**i) for i,x in enumerate(a)]
        e=energy(b)
        if e<best[0]:best=(e,('repalt',p,sh,b))
print(best[0],best[1][:3])
print(''.join('+' if x>0 else '-' for x in best[1][3]))
