import sys
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
for p in sys.argv[1:]:
    s=open(p).read()
    s=''.join(c for c in s if c in '+-')
    n=len(s); N=n
    x=[0]+[1 if c=='+' else -1 for c in s]
    print(p, "len",n,"E",energy(x))
