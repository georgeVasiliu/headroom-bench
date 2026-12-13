import sys
def counts(A):
    n=len(A)
    s=set(); p=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            s.add(ai+A[j]); p.add(ai*A[j])
    return len(s),len(p)
def rep(A,name=""):
    s,p=counts(A)
    print(name, len(set(A)), s,p,s+p, 10100-s-p)
