import itertools
N=178
def E(seq):
    n=len(seq)
    e=0
    for k in range(1,n):
        c=sum(seq[i]*seq[i+k] for i in range(n-k))
        e+=c*c
    return e
def legendre(p):
    sq=set((i*i)%p for i in range(1,p))
    return [1 if (i%p) in sq else -1 for i in range(p)]
primes=[167,173,179,181,191,193,197,199,211]
best=None
for p in primes:
    L=legendre(p)
    if p>=N:
        for rot in range(p):
            s=[L[(rot+i)%p] for i in range(p)]
            # truncate: keep N consecutive
            t=s[:N]
            e=E(t)
            if best is None or e<best[0]: best=(e,('trunc',p,rot),t)
            # delete d=p-N elements
            d=p-N
            if d<=2:
                for idx in itertools.combinations(range(p),d):
                    t=[s[j] for j in range(p) if j not in idx]
                    e=E(t)
                    if e<best[0]: best=(e,('del',p,rot,idx),t)
    else:
        for rot in range(p):
            s=[L[(rot+i)%p] for i in range(p)]
            for pad in itertools.product([1,-1],repeat=N-p):
                t=s+list(pad)
                e=E(t)
                if best is None or e<best[0]: best=(e,('pad',p,rot,pad),t)
print(best[0],best[1])
open('leg.txt','w').write(''.join('+' if x>0 else '-' for x in best[2]))
print(best[0], 15842000000//best[0])
