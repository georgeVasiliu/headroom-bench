N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]
            E+=t*t
    return E
def show(name,x):
    print(name, energy(x))
x=[0]+[1 if i%2==1 else -1 for i in range(1,N+1)]; show("alt",x)
x=[0]+[1 if (i%4)in(1,2) else -1 for i in range(1,N+1)]; show("p4",x)
x=[0]+[1 if (i%8)in(1,2,3,4) else -1 for i in range(1,N+1)]; show("p8",x)
x=[0]+[1 if (i%16)in range(1,9) else -1 for i in range(1,N+1)]; show("p16",x)
def tm(i):
    return 1 if bin(i).count('1')%2==0 else -1
x=[0]+[tm(i) for i in range(1,N+1)]; show("thue-morse",x)
def v2(i):
    c=0
    while i%2==0: c+=1;i//=2
    return c
x=[0]+[1 if v2(i)%2==0 else -1 for i in range(1,N+1)]; show("v2par",x)
# Legendre symbols
def leg(n,p):
    if n%p==0: return 0
    return 1 if pow(n,(p-1)//2,p)==1 else -1
for p in [653,641,647,631,607,601,599,587,577,571,569,563,557,547,541,523,521,509,503,499,491,487,479,467,463,461,457,449,443,439,433,431,421,419,409,401,397,389,383,379,373,367,359,353,349,347,337,331,317,313,311,307,293,283,281,277,271,269,263,257,251,241,239,233,229,227,223,211,199,197,193,191,181,179,173,167,163,157,151,149,139,137,131,127,113,109,107,103,101,97,89,83,79,73,71,67,61,59,53,47,43,41,37,31,29,23,19,17,13,11,7,5,3]:
    x=[0]+[leg(i,p) for i in range(1,N+1)]
    if all(v!=0 for v in x[1:]):
        show("legendre%d"%p,x)
