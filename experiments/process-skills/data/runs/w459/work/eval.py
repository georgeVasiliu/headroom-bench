import sys
def E_of(fn):
    s=''.join(open(fn).read().split())
    a=[1 if c=='+' else -1 for c in s]
    n=len(a); E=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); E+=c*c
    return n,E,(10**6*n*n)//(2*E)
for f in sys.argv[1:]:
    try:
        n,E,sc=E_of(f); print(f,"n=%d E=%d score=%d F=%.4f"%(n,E,sc,n*n/(2*E)))
    except Exception as e: print(f,"ERR",e)
