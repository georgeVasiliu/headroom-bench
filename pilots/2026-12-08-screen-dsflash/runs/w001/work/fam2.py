from eval import obj
LIM=10**9
best=(10**9,None)
def prune(A):
    A=set(A)
    while len(A)>100:
        bv=None;bx=None
        for x in A:
            v=obj(A-{x})
            if bv is None or v<bv: bv=v;bx=x
        A.discard(bx)
    return A
res=[]
for d in range(2,21):
    for m in range(2,70):
        for K in range(1,12):
            A=set(i*d**j for i in range(1,m+1) for j in range(K+1) if i*d**j<=LIM)
            if 100<=len(A)<=115:
                if len(A)>100: A=prune(A)
                if len(A)==100:
                    o=obj(A)
                    res.append((o[0],d,m,K,o))
res.sort()
for r in res[:15]: print(r)
