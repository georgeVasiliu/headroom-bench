from fractions import Fraction as F
import itertools, sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for x,y in cur]))
SH=list(sh)
N=47
def nullspace_solve(vecs, nv):
    # find w (len nv) with w.vecs[i] constant all i
    # unknowns w0..w(nv-1), S. equations w.(v_i - v_0)=0, w.v_0 - S =0
    rows=[]
    for i in range(1,len(vecs)):
        rows.append([F(x) for x in [vecs[i][j]-vecs[0][j] for j in range(nv)]]+[F(0)])
    rows.append([F(x) for x in vecs[0]]+[F(-1)])
    # gaussian
    ncol=nv+1
    piv=[]
    r=0
    M=[row[:] for row in rows]
    for c in range(ncol):
        pr=None
        for i in range(r,len(M)):
            if M[i][c]!=0: pr=i; break
        if pr is None: continue
        M[r],M[pr]=M[pr],M[r]
        pv=M[r][c]
        M[r]=[x/pv for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]!=0:
                f=M[i][c]
                M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    free=[c for c in range(ncol) if c not in piv]
    sols=[]
    for fc in free:
        v=[F(0)]*ncol
        v[fc]=F(1)
        for i,c in enumerate(piv):
            v[c]=-M[i][fc]
        sols.append(v)
    return sols, piv, free

for per in [(2,2),(3,3),(4,4),(2,3),(3,2),(2,4),(4,2),(5,5),(3,5),(5,3),(6,6),(2,7),(7,2),(3,4),(4,3),(1,7),(7,1),(4,7),(7,4),(2,5),(5,2)]:
    p,q=per; nv=p*q
    vecs=[]
    for s in SH:
        for tx in range(p):
            for ty in range(q):
                v=[0]*nv
                for x,y in s:
                    v[((x+tx)%p)*q+((y+ty)%q)]+=1
                vecs.append(v)
    sols,piv,free=nullspace_solve(vecs,nv)
    good=[]
    for w in sols:
        S=w[nv]
        vals=[w[(x%p)*q+(y%q)] for y in range(N) for x in range(N)]
        T=sum(vals); mn=min(vals); mx=max(vals)
        if S==0: 
            if T!=0: good.append((w,S,T,mn,mx,None))
            continue
        b1=None
        if S>7*mn: b1=(T-2209*mn)/(S-7*mn)
        b2=None
        if S<7*mx: b2=(2209*mx-T)/(7*mx-S)
        cand=[x for x in (b1,b2) if x is not None]
        if cand:
            ub=min(cand)
            good.append((w,S,T,mn,mx,float(ub)))
    print('period',per,'nullity',len(sols))
    seen=set()
    for (w,S,T,mn,mx,ub) in good:
        key=tuple(w)
        if key in seen: continue
        seen.add(key)
        print('   w=',[str(x) for x in w],'S',S,'T',T,'mn',mn,'mx',mx,'ub',ub)
    sys.stdout.flush()
