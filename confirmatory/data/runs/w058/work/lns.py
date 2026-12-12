import random, time, sys
N=47
NN=N*N
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur)); SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)
PL=[]
seen=set()
for s in SH:
    mw=max(c[0] for c in s)+1; mh=max(c[1] for c in s)+1
    for ty in range(N-mh+1):
        for tx in range(N-mw+1):
            cs=tuple(sorted((ty+c[1])*N+(tx+c[0]) for c in s))
            if cs in seen: continue
            seen.add(cs); PL.append(cs)
print('placements',len(PL),flush=True)
PMASK=[sum(1<<c for c in pl) for pl in PL]
anch={}
for pid,pl in enumerate(PL):
    anch.setdefault(pl[0],[]).append(pid)
PAR=[((i%N)+(i//N))&1 for i in range(NN)]

def greedy(order):
    used=0; res=[]
    bycell={}
    for pid in order:
        for c in PL[pid]: bycell.setdefault(c,[]).append(pid)
    for y in range(N):
        for x in range(N):
            c=y*N+x
            if used>>c&1: continue
            for pid in bycell.get(c,()):
                if PMASK[pid]&used: continue
                res.append(pid); used|=PMASK[pid]; break
    return res

def build_region(Rset):
    """returns (cells list, lidx dict, cands list of (mask,pid), bycell_local list, evenmask, even_count)"""
    cells=sorted(Rset)
    m=len(cells)
    lidx={c:i for i,c in enumerate(cells)}
    cands=[]
    for c in cells:
        for pid in anch.get(c,()):
            pl=PL[pid]
            ok=True
            for x in pl:
                if x not in Rset: ok=False; break
            if not ok: continue
            mask=0
            for x in pl: mask|=1<<lidx[x]
            cands.append((mask,pid))
    bycell=[[] for _ in range(m)]
    for ci,(mask,pid) in enumerate(cands):
        mm=mask
        while mm:
            low=mm&-mm; i=low.bit_length()-1; mm^=low
            bycell[i].append(ci)
    evenmask=0
    ev=[]
    for i,c in enumerate(cells):
        if PAR[c]==0:
            evenmask|=1<<i; ev.append(i)
    evenbyset=[None]*m
    for i in ev: evenbyset[i]=bycell[i]
    return cells,lidx,cands,evenbyset,evenmask,len(ev)

def refill(Rset,target,nodelimit=20000):
    cells,lidx,cands,evenbyset,evenmask,nev=build_region(Rset)
    n=len(cells)
    full_even=evenmask
    res=[]
    nodes=[0]
    def dfs(covered,placed,skipped,chosen):
        nodes[0]+=1
        if nodes[0]>nodelimit: raise TimeoutError
        unc=full_even&~covered
        if unc==0:
            if placed==target: return True
            return False
        if placed+(unc.bit_count())//4<target: return False
        # MRV
        besti=-1;bestopts=None
        u=unc
        while u:
            low=u&-u; i=low.bit_length()-1; u^=low
            opts=[ci for ci in evenbyset[i] if not (cands[ci][0]&covered)]
            if bestopts is None or len(opts)<len(bestopts):
                besti=i;bestopts=opts
                if len(opts)<=1: break
        for ci in bestopts:
            mask=cands[ci][0]
            chosen.append(ci)
            if dfs(covered|mask,placed+1,skipped,chosen): return True
            chosen.pop()
        if skipped>0 and besti>=0:
            if dfs(covered|(1<<besti),placed,skipped-1,chosen): return True
        return False
    evcount=nev
    allowed=evcount-4*target
    if allowed<0: return None
    try:
        chosen=[]
        if dfs(0,0,allowed,chosen):
            return [cands[ci][1] for ci in chosen]
    except TimeoutError:
        pass
    return None

def save(sol,fn='solution.txt'):
    with open(fn,'w') as f:
        for pid in sol:
            pl=PL[pid]
            f.write(' '.join('%d %d'%(c%N,c//N) for c in pl)+'\n')

def main():
    tl=float(sys.argv[1]) if len(sys.argv)>1 else 60
    seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
    rnd=random.Random(seed)
    best=None
    for t in range(15):
        o=list(range(len(PL))); rnd.shuffle(o)
        g=greedy(o)
        if best is None or len(g)>len(best): best=g; print('init greedy',len(best),flush=True)
    sol=list(best)
    save(sol)
    occ=0
    for pid in sol: occ|=PMASK[pid]
    t0=time.time()
    it=0
    bestcount=len(sol)
    while time.time()-t0<tl:
        it+=1
        w=rnd.choice([6,8,10,12,14]); h=rnd.choice([6,8,10,12,14])
        x0=rnd.randrange(0,N-w+1); y0=rnd.randrange(0,N-h+1)
        Rset=set()
        for y in range(y0,y0+h):
            base=y*N
            for x in range(x0,x0+w): Rset.add(base+x)
        # find pieces intersecting Rset
        Rmask=0
        for c in Rset: Rmask|=1<<c
        keep=[]; removed=[]
        for pid in sol:
            if PMASK[pid]&Rmask: removed.append(pid)
            else: keep.append(pid)
        newR=set(Rset)
        for pid in removed: newR.update(PL[pid])
        nev=sum(1 for c in newR if PAR[c]==0)
        UB=min(nev//4,len(newR)//7)
        if UB<=len(removed): continue
        got=None
        for target in range(UB,len(removed),-1):
            r=refill(frozenset(newR),target,nodelimit=8000)
            if r is not None: got=r; break
        if got is not None:
            sol=keep+got
            bestcount=len(sol)
            save(sol)
            print('iter',it,'improved to',bestcount,'time',round(time.time()-t0,1),flush=True)
        else:
            # plateau move: refill with same count
            r=refill(frozenset(newR),len(removed),nodelimit=3000)
            if r is not None: sol=keep+r
        # recompute occ occasionally not needed
    print('final',len(sol),'iters',it)
    save(sol)

main()
