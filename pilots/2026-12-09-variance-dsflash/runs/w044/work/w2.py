import time
LIM=10**9
def smooths(primes, cap=LIM):
    vals=[1]
    for p in primes:
        nv=[]
        for v in vals:
            x=v
            while x<=cap:
                nv.append(x); x*=p
        vals=nv
    return sorted(set(vals))
def score(A):
    n=len(A); s=set(); p=set()
    for i in range(n):
        ai=A[i]
        for j in range(i,n):
            s.add(ai+A[j]); p.add(ai*A[j])
    return len(s),len(p)
def rep(name,A):
    A=sorted(set(A))
    s,p=score(A)
    print(f"{name}: n={len(A)} sum={s} prod={p} tot={s+p} score={10100-s-p} max={max(A)}")
    return s+p
ps=[2,3,5,7,11,13,17,19,23,29,31]
for k in range(1,len(ps)+1):
    S=smooths(ps[:k])
    if len(S)>=100:
        rep(f"100 smallest smooth {ps[:k]}", S[:100])
