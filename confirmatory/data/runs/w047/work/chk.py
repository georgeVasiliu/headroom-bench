import sys
def load(p):
    s=''.join(open(p).read().split())
    return [1 if c=='+' else -1 for c in s]
for p in sys.argv[1:]:
    a=load(p); n=len(a)
    C=[sum(a[i]*a[i+k] for i in range(n-k)) for k in range(1,n)]
    print(p,n,"E=",sum(c*c for c in C),"odd-only E=",sum(C[k-1]**2 for k in range(1,n,2)),"even:",sum(C[k-1]**2 for k in range(2,n,2)))
