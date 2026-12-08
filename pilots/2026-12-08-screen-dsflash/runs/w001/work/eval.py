import sys
def obj(A):
    A=list(A); n=len(A)
    s=set(); p=set()
    for i in range(n):
        ai=A[i]
        s.add(ai+ai); p.add(ai*ai)
        for j in range(i+1,n):
            s.add(ai+A[j]); p.add(ai*A[j])
    return len(s)+len(p), len(s), len(p)

if __name__=="__main__":
    A=[int(x) for x in sys.argv[1:]] if len(sys.argv)>1 else list(range(1,101))
    print(obj(A))
