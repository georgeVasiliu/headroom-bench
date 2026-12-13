import sys
def isprime(n):
    if n<2: return False
    i=2
    while i*i<=n:
        if n%i==0: return False
        i+=1
    return True
def legendre(p):
    chi=[0]*p
    for x in range(1,p):
        chi[x]=1 if pow(x,(p-1)//2,p)==1 else -1
    chi[0]=1
    return chi
def E(a):
    n=len(a)
    return sum(sum(a[i]*a[i+k] for i in range(n-k))**2 for k in range(1,n))
best=(10**18,None,None,None)
for p in range(178,230):
    if not isprime(p): continue
    chi=legendre(p)
    for sgn0 in (1,-1):
        c=chi[:]; c[0]=sgn0
        for r in range(p):
            # cyclic window of length 178 starting at r
            a=[c[(r+i)%p] for i in range(178)]
            e=E(a)
            if e<best[0]:
                best=(e,p,r,(''.join('+' if v>0 else '-' for v in a)))
print(best[0],best[1],best[2])
open('/work/leg.txt','w').write(best[3]+'\n')
print('MF',178*178/(2*best[0]))
