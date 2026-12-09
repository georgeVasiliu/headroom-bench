import sys, itertools, time

def score(A):
    n=len(A)
    s=set(); p=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            s.add(ai+A[j]); p.add(ai*A[j])
    return len(s), len(p)

def rep(name,A):
    A=sorted(set(A))
    s,p=score(A)
    print(f"{name}: n={len(A)} |A+A|={s} |A*A|={p} tot={s+p} score={10100-s-p} max={max(A)}")

t=time.time()
rep("1..100", list(range(1,101)))
# multiplicative boxes
def box(primes, dims, shift=0):
    A=[]
    def rec(i,val):
        if i==len(primes):
            A.append(val); return
        v=val
        for e in range(dims[i]+1):
            rec(i+1,v)
            v*=primes[i]
    rec(0,1)
    return A
rep("2^i3^j 9x9", box([2,3],[9,9]))
rep("2,3,5 4x4x4", box([2,3,5],[4,4,4]))
print("time",time.time()-t)
