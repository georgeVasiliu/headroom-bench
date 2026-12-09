def ev(A):
    n=len(A); S=set(); P=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            S.add(ai+A[j]); P.add(ai*A[j])
    return len(S),len(P)
best=None
for I in range(3,201,2):
    A=[n for n in range(1,20000) if (n//(n&-n))<=I]
    if len(A)<100: continue
    A=A[:100]
    s,p=ev(A)
    if best is None or s+p<best[0]: best=(s+p,I,s,p)
    print(I,s,p,s+p,10100-s-p)
print("BEST",best)
