import itertools, time
LIM=10**9
def smooths(primes):
    vals=[1]
    for p in primes:
        nv=[]
        for v in vals:
            x=v
            while x<=LIM:
                nv.append(x); x*=p
        vals=nv
    return sorted(set(vals))
for ps in [[2,3],[2,3,5],[2,3,5,7],[2,3,5,7,11],[2,3,5,7,11,13],[2,3,5,7,11,13,17]]:
    t=time.time()
    S=smooths(ps)
    n=len(S)
    best=[]
    if n>=100:
        for i in range(n-99):
            L=S[i+99]-S[i]
            best.append((L,S[i],i))
        best.sort()
        print(ps,"count",n,"best windows (len,start):",[(l,s) for l,s,_ in best[:5]])
    else:
        print(ps,"count",n)
    print("  t",round(time.time()-t,2))
