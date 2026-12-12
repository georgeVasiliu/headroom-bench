import random, sys, time, math
N=47; NN=N*N
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells);my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set();cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur));SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)
pls=[];pminx=[];pminy=[];pmaxx=[];pmaxy=[]
for s in SH:
    w=max(c[0] for c in s)+1;h=max(c[1] for c in s)+1
    for ox in range(N-w+1):
        for oy in range(N-h+1):
            pls.append(tuple((c[0]+ox)*N+(c[1]+oy) for c in s))
            pminx.append(ox);pminy.append(oy);pmaxx.append(ox+w-1);pmaxy.append(oy+h-1)
cellpl=[[] for _ in range(NN)]
for pi,pl in enumerate(pls):
    for c in pl: cellpl[c].append(pi)
cellpl=[tuple(x) for x in cellpl]

def load(fn):
    occ=[-1]*NN; chosen=[]
    for line in open(fn):
        t=line.split()
        if not t: continue
        v=list(map(int,t))
        cells=[v[2*i]*N+v[2*i+1] for i in range(7)]
        if any(occ[c]>=0 for c in cells): continue
        for c in cells: occ[c]=len(chosen)
        chosen.append(cells)
    return occ,chosen

def refill(occ,rx0,ry0,rx1,ry1,rng,shuf=True):
    free=[x*N+y for x in range(rx0,rx1) for y in range(ry0,ry1) if occ[x*N+y]<0]
    if shuf: rng.shuffle(free)
    added=0
    for c in free:
        if occ[c]>=0: continue
        pick=None
        for p in cellpl[c]:
            if pminx[p]<rx0 or pminy[p]<ry0 or pmaxx[p]>=rx1 or pmaxy[p]>=ry1: continue
            pl=pls[p]; ok=True
            for cc in pl:
                if occ[cc]>=0: ok=False;break
            if ok: pick=pl;break
        if pick is None: continue
        for cc in pick: occ[cc]=1
        added+=1
    return added

occ,chosen=load(sys.argv[1])
cur_pieces=list(chosen)
cur_occ=[(-1 if c<0 else 1) for c in occ]
T=float(sys.argv[4]); TL=float(sys.argv[3])
rng=random.Random(int(sys.argv[2]))
t0=time.time()
best=list(chosen); bestn=len(chosen)
cur_occ=list(occ); cur_n=len(chosen)
best_occ=list(occ)
it=0
while time.time()-t0<TL:
    it+=1
    ww=rng.randint(5,12); wh=rng.randint(5,12)
    wx=rng.randint(0,N-ww); wy=rng.randint(0,N-wh)
    rx0=max(0,wx-3); ry0=max(0,wy-3); rx1=min(N,wx+ww+3); ry1=min(N,wy+wh+3)
    pieces=cur_pieces
    rem_idx=set()
    for i,pl in enumerate(pieces):
        for c in pl:
            x=c//N; y=c%N
            if wx<=x<wx+ww and wy<=y<wy+wh: rem_idx.add(i); break
    if not rem_idx: continue
    occ2=list(cur_occ)
    for i in rem_idx:
        for c in pieces[i]: occ2[c]=-1
    newpieces=[pl for i,pl in enumerate(pieces) if i not in rem_idx]
    added=refill(occ2,rx0,ry0,rx1,ry1,rng)
    newn=len(newpieces)+added
    if newn>=cur_n or (rng.random()<math.exp((newn-cur_n)/T)):
        cur_occ=occ2; cur_pieces=newpieces; cur_n=newn
        if cur_n>bestn:
            bestn=cur_n; best=list(cur_pieces)
            print("it",it,"best",bestn,"t=%.2f"%(time.time()-t0)); sys.stdout.flush()
    # rebuild cur_occ occupancy values consistent (only -1/1 matters)
print("final",bestn,"iters",it)
with open(sys.argv[5],'w') as f:
    for cells in best:
        f.write(' '.join('%d %d'%(c//N,c%N) for c in cells)+'\n')
