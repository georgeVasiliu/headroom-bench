import random, time, sys
N=47; NN=N*N
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur)); SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)
PL=[]; seen=set()
for s in SH:
    mw=max(c[0] for c in s)+1; mh=max(c[1] for c in s)+1
    for ty in range(N-mh+1):
        for tx in range(N-mw+1):
            cs=tuple(sorted((ty+c[1])*N+(tx+c[0]) for c in s))
            if cs in seen: continue
            seen.add(cs); PL.append(cs)
PMASK=[sum(1<<c for c in pl) for pl in PL]
PID={pl:i for i,pl in enumerate(PL)}
anch={}
for pid,pl in enumerate(PL): anch.setdefault(pl[0],[]).append(pid)
PAR=[((i%N)+(i//N))&1 for i in range(NN)]

def load(fn):
    sol=[]
    for line in open(fn):
        v=list(map(int,line.split()))
        if not v: continue
        cs=tuple(sorted(v[2*i+1]*N+v[2*i] for i in range(7)))
        sol.append(PID[cs])
    return sol

def save(sol,fn='solution.txt'):
    with open(fn,'w') as f:
        for pid in sol:
            f.write(' '.join('%d %d'%(c%N,c//N) for c in PL[pid])+'\n')

class State:
    __slots__=('cells','m','cands','evenbyset','evenmask','nev','n')
    pass

def prepare(Rset):
    st=State()
    inR=bytearray(NN)
    for c in Rset: inR[c]=1
    cells=sorted(Rset)
    st.cells=cells; st.m=len(cells)
    lidx={c:i for i,c in enumerate(cells)}
    cands=[]
    for c in cells:
        for pid in anch.get(c,()):
            pl=PL[pid]; ok=True
            for x in pl:
                if not inR[x]: ok=False; break
            if not ok: continue
            mask=0
            for x in pl: mask|=1<<lidx[x]
            cands.append((mask,pid))
    bycell=[[] for _ in range(st.m)]
    for ci,(mask,pid) in enumerate(cands):
        mm=mask
        while mm:
            low=mm&-mm; i=low.bit_length()-1; mm^=low
            bycell[i].append(ci)
    evenmask=0; nev=0
    for i,c in enumerate(cells):
        if PAR[c]==0:
            evenmask|=1<<i; nev+=1
    evenbyset=[None]*st.m
    for i,c in enumerate(cells):
        if PAR[c]==0: evenbyset[i]=bycell[i]
    st.cands=cands; st.evenbyset=evenbyset; st.evenmask=evenmask; st.nev=nev
    st.n=st.m
    return st

def solve(st,target,nodelimit=3000):
    if st.nev-4*target<0: return None
    cands=st.cands; evenbyset=st.evenbyset; full_even=st.evenmask
    nodes=[0]; chosen=[]
    sys.setrecursionlimit(10000)
    def dfs(covered,placed,skipped):
        nodes[0]+=1
        if nodes[0]>nodelimit: raise TimeoutError
        unc=full_even&~covered
        if unc==0:
            return placed==target
        if placed+(unc.bit_count())//4<target: return False
        besti=-1;bestopts=None
        u=unc
        while u:
            low=u&-u; i=low.bit_length()-1; u^=low
            opts=[]
            for ci in evenbyset[i]:
                if not (cands[ci][0]&covered): opts.append(ci)
            if bestopts is None or len(opts)<len(bestopts):
                besti=i;bestopts=opts
                if len(opts)<=1: break
        for ci in bestopts:
            chosen.append(ci)
            if dfs(covered|cands[ci][0],placed+1,skipped): return True
            chosen.pop()
        if skipped>0:
            if dfs(covered|(1<<besti),placed,skipped-1): return True
        return False
    try:
        if dfs(0,0,st.nev-4*target):
            return [cands[ci][1] for ci in chosen]
    except TimeoutError:
        pass
    return None

def main():
    tl=float(sys.argv[1]) if len(sys.argv)>1 else 60
    seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
    rnd=random.Random(seed)
    sol=load('solution.txt')
    print('start',len(sol),flush=True)
    t0=time.time(); it=0; best=len(sol)
    while time.time()-t0<tl:
        it+=1
        w=rnd.choice([7,9,11,13,15,17]); h=rnd.choice([7,9,11,13,15,17])
        if rnd.random()<0.3: w=rnd.randrange(6,26); h=rnd.randrange(6,26)
        x0=rnd.randrange(0,N-w+1); y0=rnd.randrange(0,N-h+1)
        Rmask=0
        for y in range(y0,y0+h):
            for x in range(x0,x0+w): Rmask|=1<<(y*N+x)
        keep=[]; removed=[]; newR=set()
        for y in range(y0,y0+h):
            for x in range(x0,x0+w): newR.add(y*N+x)
        for pid in sol:
            if PMASK[pid]&Rmask:
                removed.append(pid); newR.update(PL[pid])
            else: keep.append(pid)
        st=prepare(newR)
        UB=min(st.nev//4,len(newR)//7)
        nr=len(removed)
        if UB>nr:
            got=solve(st,nr+1,3000)
            if got is not None:
                sol=keep+got; best=len(sol); save(sol)
                print('it',it,'->',best,'t=%.1f'%(time.time()-t0),flush=True)
                # try to push further
                while len(sol)<UB:
                    g2=solve(st,len(sol)-len(keep)+1,2000)
                    if g2 is None: break
                    sol=keep+g2; best=len(sol); save(sol)
                    print('it',it,'->',best,'t=%.1f'%(time.time()-t0),flush=True)
                continue
        r=solve(st,nr,1500)
        if r is not None: sol=keep+r
    print('final',len(sol),'iters',it)
    save(sol)
main()
