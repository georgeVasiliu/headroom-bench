def ev(A):
    n=len(A); S=set(); P=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            S.add(ai+A[j]); P.add(ai*A[j])
    return len(S),len(P)
def gen(P,M):
    res=[]
    for mm in range(1,M+1):
        if any(mm%p==0 for p in P): continue
        stack=[mm]; seen=set()
        while stack:
            y=stack.pop()
            if y in seen: continue
            seen.add(y); res.append(y)
            for p in P:
                if y*p<=10**7: stack.append(y*p)
    return sorted(set(res))
R=gen([2,3,5],11)
A=R[:100]
print(A)
print("max",max(A),"count in set",len(R))
s,p=ev(A); print(s,p,s+p,10100-s-p)
# range of products
print("maxprod",max(A)**2)
