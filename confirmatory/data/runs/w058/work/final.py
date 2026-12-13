import random, time, sys, os
N=47; NN=N*N
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur)); SH.add(norm([(-x,y) for (x,y) in cur]))
PL=[]; seen=set()
for s in sorted(SH):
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
FULL=(1<<NN)-1
def load(fn):
    sol=[]
    for line in open(fn):
        v=list(map(int,line.split()))
        if not v: continue
        sol.append(PID[tuple(sorted(v[2*i+1]*N+v[2*i] for i in range(7)))])
    return sol
def save(sol):
    tmp='solution_new.txt'
    with open(tmp,'w') as f:
        for pid in sol:
            f.write(' '.join('%d %d'%(c%N,c//N) for c in PL[pid])+'\n')
    os.replace(tmp,'solution.txt')
def prepare(Rset):
    inR=bytearray(NN)
    for c in Rset: inR[c]=1
    cells=sorted(Rset); m=len(cells)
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
    bycell=[[] for _ in range(m)]
    for ci,(mask,pid) in enumerate(cands):
        mm=mask
        while mm:
            low=mm&-mm; i=low.bit_length()-1; mm^=low
            bycell[i].append(ci)
    evenmask=0; nev=0; evenbyset=[None]*m
    for i,c in enumerate(cells):
        if PAR[c]==0:
            evenmask|=1<<i; nev+=1; evenbyset[i]=bycell[i]
    return cands,evenbyset,evenmask,nev
def solve(st,target,nodelimit):
    cands,evenbyset,full_even,nev=st
    if nev-4*target<0: return None
    nodes=[0]; chosen=[]
    def dfs(covered,placed,skipped):
        nodes[0]+=1
        if nodes[0]>nodelimit: raise TimeoutError
        unc=full_even&~covered
        if unc==0: return placed==target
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
        if dfs(0,0,nev-4*target): return [cands[ci][1] for ci in chosen]
    except TimeoutError: pass
    return None
def main():
    tl=float(sys.argv[1]); rnd=random.Random(int(sys.argv[2]))
    sol=load('solution.txt'); occ=0
    for pid in sol: occ|=PMASK[pid]
    best=len(sol); t0=time.time(); it=0; impr=0
    holes=[c for c in range(NN) if not (occ>>c)&1]
    while time.time()-t0<tl:
        it+=1
        if holes and rnd.random()<0.75:
            c=rnd.choice(holes); cx=c%N; cy=c//N
            w=rnd.choice([10,12,14,16]); h=rnd.choice([10,12,14,16])
            x0=min(max(0,cx-rnd.randrange(0,max(1,w-1))),N-w); y0=min(max(0,cy-rnd.randrange(0,max(1,h-1))),N-h)
        else:
            w=rnd.randrange(6,16); h=rnd.randrange(6,16)
            x0=rnd.randrange(0,N-w+1); y0=rnd.randrange(0,N-h+1)
        Rmask=0; newR=set()
        for y in range(y0,y0+h):
            for x in range(x0,x0+w):
                cc=y*N+x; Rmask|=1<<cc; newR.add(cc)
        keep=[]; removed=[]
        for pid in sol:
            if PMASK[pid]&Rmask: removed.append(pid); newR.update(PL[pid])
            else: keep.append(pid)
        nr=len(removed)
        st=prepare(newR)
        UB=min(st[3]//4,len(newR)//7)
        if UB<=nr: continue
        got=solve(st,nr+1,2500)
        if got is not None:
            sol=keep+got; save(sol); best=len(sol); impr+=1
            print('improve',best,'it',it,'t=%.2f'%(time.time()-t0),flush=True)
            occ=0
            for pid in sol: occ|=PMASK[pid]
            holes=[c for c in range(NN) if not (occ>>c)&1]
        else:
            r=solve(st,nr,60)
            if r is not None: sol=keep+r
    print('final',len(sol),'iters',it,'impr',impr)
main()
