def ev(A):
    n=len(A); S=set(); P=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            S.add(ai+A[j]); P.add(ai*A[j])
    return len(S),len(P)

def rep(name,A):
    if len(set(A))!=100:
        print(name,"size",len(set(A)),"-skip"); return None
    s,p=ev(A); print("%-40s s=%5d p=%6d tot=%6d score=%6d"%(name,s,p,s+p,10100-s-p)); return s+p

# family: numbers whose odd part <= I, n <= N
for I in [9,15,25,33,49]:
  for N in [100,150,200,300,400,600,1000,2000]:
    A=[n for n in range(1,N+1) if (n//(n&-n))<=I]
    if len(A)>=100:
        # take 100 smallest? or all if exactly
        A=sorted(A)[:100]
        rep("oddpart<=%d N=%d"%(I,N),A)
