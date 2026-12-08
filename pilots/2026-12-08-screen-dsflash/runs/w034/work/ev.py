def score(A):
    n=len(A)
    s=set(); p=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            s.add(ai+A[j]); p.add(ai*A[j])
    return len(s),len(p)
if __name__=="__main__":
    import sys
    A=list(range(1,101))
    print("AP1..100",score(A))
