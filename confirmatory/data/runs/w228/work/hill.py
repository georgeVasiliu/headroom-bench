import sys
def load(f): return [list(map(int,l.split())) for l in open(f) if l.strip()]
def tot(sq):
    n=len(sq); s=0
    for r in range(n):
        for r2 in range(r+1,n):
            pos=[0]*n
            for c in range(n): pos[sq[r2][c]]=c
            for c in range(n):
                c2=pos[sq[r][c]]
                if c2>c and pos[sq[r][c2]]==c: s+=1
    return s
def fillings(sq,r1,r2):
    n=len(sq)
    used=[[False]*n for _ in range(n)]
    for r in range(n):
        if r==r1 or r==r2: continue
        for c in range(n): used[c][sq[r][c]]=True
    adj=[[s for s in range(n) if not used[c][s]] for c in range(n)]
    symcols=[[] for _ in range(n)]
    for c in range(n):
        for s in adj[c]: symcols[s].append(c)
    for c in range(n): assert len(adj[c])==2
    for s in range(n): assert len(symcols[s])==2
    # cycles alternating column/symbol
    visc=[False]*n; viss=[False]*n
    cycles=[]
    for st in range(n):
        if visc[st]: continue
        cols=[]; syms=[]
        cur=st; prev=-1; prevtype=0
        while True:
            visc[cur]=True; cols.append(cur)
            nx=[x for x in adj[cur] if x!=prev][0]
            syms.append(nx); viss[nx]=True
            d=[x for x in symcols[nx] if x!=cur][0]
            prev=nx; cur=d
            if cur==st: break
        cycles.append((cols,syms))
    res=[]
    for bits in range(1<<len(cycles)):
        match=[-1]*n
        for i,(cols,syms) in enumerate(cycles):
            L=len(cols)
            for j in range(L):
                match[cols[j]] = syms[j] if ((bits>>i)&1)==0 else syms[(j-1)%L]
        res.append(match)
    return res
def try_improve(sq):
    n=len(sq); best=(tot(sq),None)
    for r1 in range(n):
        for r2 in range(r1+1,n):
            for m in fillings(sq,r1,r2):
                new=[row[:] for row in sq]
                new[r1]=m
                new[r2]=[ ([s for s in range(n) if s!=m[c]][0]) for c in range(n)]
                v=tot(new)
                if v>best[0]: best=(v,(r1,r2,new))
    return best
f=sys.argv[1]; sq=load(f)
print("start",tot(sq))
while True:
    b=try_improve(sq)
    if b[1] is None: break
    sq=b[1][2]; print("improved",b[0])
print("final",tot(sq))
open('hill_'+f,'w').write("\n".join(" ".join(map(str,r)) for r in sq)+"\n")
