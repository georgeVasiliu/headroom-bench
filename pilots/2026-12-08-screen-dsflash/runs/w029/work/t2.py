import itertools
N=6
def C(a,k):
    return sum(a[i]*a[i+k] for i in range(len(a)-k))
res=[]
for a in itertools.product([1,-1],repeat=N):
    if all(C(a,k)==0 for k in [1,3,5]):
        res.append(a)
print(len(res))
for a in res[:10]: print(a,[C(a,k) for k in range(1,N)])
# check reversal relation a[m]=s_m*a[N+1-m] 1-indexed
for a in res[:5]:
    s=[a[m-1]*a[N-m] for m in range(1,N+1)]
    print(s)
