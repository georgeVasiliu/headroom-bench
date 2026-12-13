import sys
def ev(A):
    n=len(A)
    S=set(); P=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            S.add(ai+A[j]); P.add(ai*A[j])
    return len(S),len(P)

A=list(range(1,101))
s,p=ev(A); print("AP1..100",s,p,s+p,10100-s-p)
