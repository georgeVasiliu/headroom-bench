import math

def isprime(n):
    if n<2: return False
    for p in range(2,int(n**0.5)+1):
        if n%p==0:return False
    return True

def energy(a):
    n=len(a); e=0; cs=[]
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); cs.append(c); e+=c*c
    return e,cs

def legendre(p):
    L=[1]*p
    for i in range(1,p):
        if pow(i,(p-1)//2,p)==1: L[i]=1
        elif i%p==0: L[i]=0
        else: L[i]=-1
    return L
# Jacobi symbol generalized for odd m
def jacobi(a,n):
    a%=n; res=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5): res=-res
        a,n=n,a
        if a%4==3 and n%4==3: res=-res
        a%=n
    return res if n==1 else 0

def jacseq(m):
    return [jacobi(i,m) for i in range(1,m)]

best=(10**9,None)
# prime p, Legendre length p, all cyclic rotations and take 178 consecutive
for p in [179,181,191,193,197,199,211,223,227,229,233,239,241,251,257,263,269,271,277,281,283,293,307,311,313,317,331,337,347,349,353,359,367,373,379,383,389,397]:
    if not isprime(p): continue
    L=legendre(p)
    for shift in range(p):
        seq=[L[(shift+i)%p] for i in range(p)]
        # take window length 178 (drop p-178)
        for start in range(0,min(p,20)): # circularly starts; shifts already cover circular, just take first 178 after shift
            pass
        a=seq[:178]
        e,cs=energy(a)
        if e<best[0]:best=(e,('leg',p,shift,a))
    # all drop positions for p=179
    if p==179:
        for drop in range(p):
            a=[L[(i+1)%p] for i in range(p) if (i+1)%p!=drop]
            # simpler rotate then remove
            e,cs=energy(a)
            if e<best[0]:best=(e,('legdrop',p,drop,a))
# Jacobi seq length m-1
for m in [179,181,183,185,187,189,191,193,195,197,199,201,203,205,207,209,211,213,215]:
    if m%2==0: continue
    a=jacseq(m)
    if len(a)!=178: continue
    e,cs=energy(a)
    if e<best[0]:best=(e,('jac',m,0,a))
    for sh in range(m-1):
        b=a[sh:]+a[:sh]
        e,cs=energy(b)
        if e<best[0]:best=(e,('jacshift',m,sh,b))
print(best[0],best[1][:3])
print(''.join('+' if x>0 else '-' for x in best[1][3]))
