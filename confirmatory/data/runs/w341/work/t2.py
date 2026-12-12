import itertools
def C(a):
    n=len(a); return [sum(a[i]*a[i+k] for i in range(n-k)) for k in range(1,n)]
def E(a): return sum(c*c for c in C(a))
for n in [10,12,14]:
    best=10**9;bs=None
    for a in itertools.product([1,-1],repeat=n):
        e=E(a)
        if e<best:best=e;bs=a
    print(n,'all best',best,''.join('+' if x>0 else '-' for x in bs), C(bs))
    # my skew def
    sk=[]
    for a in itertools.product([1,-1],repeat=n//2):
        b=list(a)+[((-1)**(n-1-i))*a[i] for i in range(n//2-1,-1,-1)]
        sk.append((E(b),b))
    sk.sort(key=lambda t:t[0])
    print('  skewbest',sk[0][0],''.join('+' if x>0 else '-' for x in sk[0][1]),C(sk[0][1]))
    # alt skew: a[n-1-i]=-(-1)^i a[i]  i.e. antisym shift
    sk2=[]
    for a in itertools.product([1,-1],repeat=n//2):
        b=list(a)+[-((-1)**(n-1-i))*a[i] for i in range(n//2-1,-1,-1)]
        sk2.append((E(b),b))
    sk2.sort(key=lambda t:t[0])
    print('  alt skewbest',sk2[0][0],''.join('+' if x>0 else '-' for x in sk2[0][1]),C(sk2[0][1]))
