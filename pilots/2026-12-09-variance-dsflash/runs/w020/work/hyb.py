def ev(A):
    n=len(A); S=set(); P=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            S.add(ai+A[j]); P.add(ai*A[j])
    return len(S),len(P)
def smooth(P,lim):
    res=set([1]); stack=[1]
    while stack:
        y=stack.pop()
        for p in P:
            z=y*p
            if z<=lim and z not in res:
                res.add(z); stack.append(z)
    return sorted(res)
sm=smooth([2,3,5,7,11],5000)
out=[]
for k in [0,5,10,15,20,25,30,35,40,45,50,55,60,70,80]:
    base=list(range(1,k+1))
    rest=[x for x in sm if x>k][:100-k]
    if len(rest)<100-k: continue
    A=base+rest
    s,p=ev(A); out.append((s+p,k,s,p,max(A)))
    print(k,s,p,s+p,10100-s-p,max(A))
out.sort(); print("BEST",out[0])
