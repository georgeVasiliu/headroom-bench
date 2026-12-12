import itertools
def E(a):
    n=len(a); s=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); s+=c*c
    return s
for n in [4,6,8]:
    best=10**9; bs=None
    for a in itertools.product([1,-1],repeat=n):
        e=E(a)
        if e<best: best=e; bs=a
    print(n,best,''.join('+' if x>0 else '-' for x in bs))
    # skew candidates: a[n-1-i] = (-1)^i a[i]  (0-indexed)
    sk=[]
    for a in itertools.product([1,-1],repeat=n//2):
        b=list(a)+[((-1)**(n-1-i))*a[i] for i in range(n//2-1,-1,-1)]
        sk.append((E(b),''.join('+' if x>0 else '-' for x in b)))
    sk.sort()
    print('  skew best',sk[0], 'count', len(sk))
    # check vanishing pattern of best skew
    b=sk[0][1]
    arr=[1 if c=='+' else -1 for c in b]
    print('  C:', [sum(arr[i]*arr[i+k] for i in range(n-k)) for k in range(1,n)])
