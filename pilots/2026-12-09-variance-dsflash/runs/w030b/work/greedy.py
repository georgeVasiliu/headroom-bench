import sys, time, random
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
N=47
FULL=(1<<N)-1
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
# placements: (r0,c0) list of (row, mask)
placements=[]
for s in shapes:
    mh=max(c[1] for c in s); mw=max(c[0] for c in s)
    for r in range(N-mh):
        for c in range(N-mw):
            rm={}
            for (dx,dy) in s:
                rm[r+dy]=rm.get(r+dy,0)|(1<<(c+dx))
            placements.append(tuple(sorted(rm.items())))
np_=len(placements)
bycell=[[] for _ in range(N*N)]
for i,p in enumerate(placements):
    for (r,m) in p:
        mm=m
        while mm:
            b=mm & -mm
            c=b.bit_length()-1
            bycell[r*N+c].append(i)
            mm^=b

def greedy(rng, cellorder):
    rows=[FULL]*N
    chosen=[]
    for cell in cellorder:
        r=cell//N; c=cell%N
        bit=1<<c
        if rows[r]&bit: continue
        cands=bycell[cell]
        n=len(cands)
        start=rng.randrange(n)
        placed=False
        for k in range(n):
            pid=cands[(start+k)%n]
            p=placements[pid]
            ok=True
            for (rr,mm) in p:
                if rows[rr]&mm: ok=False; break
            if ok:
                for (rr,mm) in p: rows[rr]|=mm
                chosen.append(pid); placed=True; break
        if not placed:
            rows[r]|=bit
    return chosen

def cells_of(pid):
    out=[]
    for (r,m) in placements[pid]:
        mm=m
        while mm:
            b=mm&-mm; out.append((r,b.bit_length()-1)); mm^=b
    return out

def write_sol(path, chosen):
    with open(path,'w') as f:
        for pid in chosen:
            f.write(' '.join('%d %d'%(r,c) for (r,c) in cells_of(pid))+'\n')

if __name__=='__main__':
    tl=float(sys.argv[1]); out=sys.argv[2]
    t0=time.time()
    best=[]
    rng=random.Random(12345)
    cells_rowmajor=list(range(N*N))
    it=0
    while time.time()-t0<tl:
        it+=1
        mode=it%3
        if mode==0:
            order=cells_rowmajor
        else:
            order=cells_rowmajor[:]
            if mode==1:
                # shuffle within blocks of rows
                for s in range(0,N*N,N*4):
                    seg=order[s:s+N*4]; rng.shuffle(seg); order[s:s+N*4]=seg
            else:
                rng.shuffle(order)
        ch=greedy(rng,order)
        if len(ch)>len(best):
            best=ch
            write_sol(out,best)
            print('iter',it,'best',len(best),'t=%.1f'%(time.time()-t0),flush=True)
    print('final',len(best),'iters',it)
