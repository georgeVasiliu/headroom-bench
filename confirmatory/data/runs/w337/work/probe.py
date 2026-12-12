import itertools
D=(7,8,9)
def nbrs(v):
    for k in range(3):
        for d in (1,-1):
            w=list(v); w[k]=(w[k]+d)%D[k]; yield tuple(w)
def induced(P):
    S=set(P)
    if len(S)!=len(P): return False
    for i,v in enumerate(P):
        for w in nbrs(v):
            if w in S:
                j=P.index(w) if len(P)<100000 else None
    return True
def check_prefix(steps,dirs):
    # build path following periodic step pattern, find longest induced prefix
    P=[(0,0,0)]
    S={(0,0,0)}
    pos={0:0}
    t=0
    while len(P)<600:
        k=steps[t%len(steps)]
        v=list(P[-1]); v[k]=(v[k]+dirs[k])%D[k]; v=tuple(v)
        # check all neighbors of v that are in S must be P[-1]
        ok=True
        for w in nbrs(v):
            if w in S and w!=P[-1]: ok=False;break
        if not ok: break
        if v in S: break
        S.add(v); P.append(v); t+=1
    return len(P),P

best=(0,None)
for perm in itertools.permutations(range(3)):
    for signs in itertools.product([1,-1],repeat=3):
        L,P=check_prefix(list(perm),signs)
        if L>best[0]: best=(L,perm,signs)
        print(L,perm,signs)
print("BEST",best[0],best[1],best[2])
