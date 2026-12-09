import itertools, random
# a-vectors in F3^2, one representative per direction
A=[(1,0),(0,1),(1,1),(1,2)]
def rel(t):
    # find nonzero c with sum c_k A[t_k] = 0 mod 3
    import itertools as it
    for c in it.product(range(3),repeat=3):
        if c==(0,0,0): continue
        s0=(c[0]*A[t[0]][0]+c[1]*A[t[1]][0]+c[2]*A[t[2]][0])%3
        s1=(c[0]*A[t[0]][1]+c[1]*A[t[1]][1]+c[2]*A[t[2]][1])%3
        if s0==0 and s1==0: return c
    return None
P=set()
for v in itertools.product(range(3),repeat=3):
    if len(set(v))==3: P.add(v)
# classes: 4 columns per class -> columns 4k..4k+3 in class k
cls=[c//4 for c in range(16)]
cons=[]
for i,j,l in itertools.combinations(range(16),3):
    cs={cls[i],cls[j],cls[l]}
    if len(cs)<3: continue
    c=rel((cls[i],cls[j],cls[l]))
    cons.append((i,j,l,c))
print('constraints',len(cons))
def viol(b):
    return sum(1 for i,j,l,c in cons if tuple((c[0]*b[i][k]+c[1]*b[j][k]+c[2]*b[l][k])%3 for k in range(3)) not in P)
random.seed(0)
best=10**9
for restart in range(30):
    b=[random.choice(list(itertools.product(range(3),repeat=3))) for _ in range(16)]
    v=viol(b)
    for step in range(20000):
        if v==0: break
        # pick violated constraint
        bad=[x for x in cons if tuple((x[3][0]*b[x[0]][k]+x[3][1]*b[x[1]][k]+x[3][2]*b[x[2]][k])%3 for k in range(3)) not in P]
        i,j,l,c=random.choice(bad)
        var=random.choice([i,j,l])
        bv=b[var]; bestv=v
        for cand in itertools.product(range(3),repeat=3):
            b[var]=cand
            nv=sum(1 for x in cons if tuple((x[3][0]*b[x[0]][k]+x[3][1]*b[x[1]][k]+x[3][2]*b[x[2]][k])%3 for k in range(3)) not in P)
            if nv<bestv: bestv=nv; bv=cand
        b[var]=bv; v=bestv
    if v<best: best=v; print('restart',restart,'viol',v)
    if best==0: break
print('best',best)
