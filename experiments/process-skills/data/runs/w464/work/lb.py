N=650
L=sum(-(-(N//d)//2) for d in range(1,N+1))
print("odd-pair count L =",L, "-> score",10**9//L)
# DP lower bound on rows 1..k jointly: state = tuple of prefix sums
def bound(ks, B=8):
    import itertools
    # state: (a1,...,ak) partial sums for rows 1..k at current index m
    # process positions m=1..N; step adds x_m to row d if d|m
    start=tuple([0]*len(ks))
    cur={start:0}
    for m in range(1,N+1):
        active=[j for j,d in enumerate(ks) if m%d==0]
        nxt={}
        for st,c in cur.items():
            for s in (1,-1):
                ns=list(st); ok=True
                for j in active:
                    ns[j]+=s
                    if abs(ns[j])>B: ok=False;break
                if not ok: continue
                nc=c+sum(v*v for v in ns)
                key=tuple(ns)
                if nxt.get(key,1<<60)>nc: nxt[key]=nc
        cur=nxt
    return min(cur.values())
for k in [1,2,3]:
    print(k, bound(list(range(1,k+1))))
