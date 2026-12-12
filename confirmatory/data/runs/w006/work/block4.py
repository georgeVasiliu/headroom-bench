import itertools
# Z_2^2 elements 0..3 with xor
def perms(n=4): return list(itertools.permutations(range(n)))
def W(delta):
    # delta: tuple of length4 (permutation of 0..3). W = sum over v of #2cycles of x->delta[x]^v
    tot=0
    for v in range(4):
        img=[delta[x]^v for x in range(4)]
        cnt=0
        seen=[False]*4
        for x in range(4):
            if not seen[x]:
                y=x; ln=0
                while not seen[y]:
                    seen[y]=True; y=img[y]; ln+=1
                if ln==2: cnt+=1
        tot+=cnt
    return tot
P=perms()
Wt={p:W(p) for p in P}
print("W distribution:", sorted(set(Wt.values())), max(Wt.values()))
# inverse and compose
def inv(p):
    q=[0]*4
    for i,x in enumerate(p): q[x]=i
    return tuple(q)
def comp(p,q): # p o q
    return tuple(p[q[i]] for i in range(4))
best=-1; bestset=None
ident=tuple(range(4))
# WLOG p0=ident
for combo in itertools.product(P,repeat=4):
    ps=[ident]+list(combo)
    tot=0
    for i in range(5):
        for j in range(i+1,5):
            tot+=Wt[comp(inv(ps[j]),ps[i])]
    if tot>best:
        best=tot; bestset=ps
print("BEST =",best,"total =",300+20*best)
print(bestset)
print([Wt[comp(inv(bestset[j]),bestset[i])] for i in range(5) for j in range(i+1,5)])
