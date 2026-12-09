import sys, itertools
def ev(A):
    A=list(A)
    s=set(); p=set()
    for i in range(len(A)):
        ai=A[i]
        for j in range(i,len(A)):
            s.add(ai+A[j]); p.add(ai*A[j])
    return len(s),len(p)
A=list(range(1,101))
s,p=ev(A); print("AP",s,p,s+p)
for (a,b) in [(1,100),(2,50),(4,25),(5,20),(10,10)]:
    for M in [10,11,20,100,1000,10**6]:
        A=[i+M*j for j in range(b) for i in range(a)]
        if max(A)>10**9: continue
        s,p=ev(A); print("grid",a,b,M,s,p,s+p)
