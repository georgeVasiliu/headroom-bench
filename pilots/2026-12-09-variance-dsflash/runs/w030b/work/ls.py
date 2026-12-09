import sys, time, random
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
N=47
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
placements=[]   # each: tuple of (row, mask)
pcells=[]       # each: list of (r,c)
for s in shapes:
    mh=max(c[1] for c in s); mw=max(c[0] for c in s)
    for r in range(N-mh):
        for c in range(N-mw):
            rm={}
            for (dx,dy) in s:
                rm[r+dy]=rm.get(r+dy,0)|(1<<(c+dx))
            placements.append(tuple(sorted(rm.items())))
            pcells.append([(r+dy,c+dx) for (dx,dy) in s])
NP=len(placements)
bycell=[[] for _ in range(N*N)]
for i,p in enumerate(placements):
    for (r,m) in p:
        mm=m
        while mm:
            b=mm&-mm; c=b.bit_length()-1
            bycell[r*N+c].append(i)
            mm^=b

class State:
    def __init__(self):
        self.occ=[0]*N
        self.pat=[-1]*(N*N)
        self.placed=[]
    def fits(self,pid):
        for (r,m) in placements[pid]:
            if self.occ[r]&m: return False
        return True
    def put(self,pid):
        for (r,m) in placements[pid]: self.occ[r]|=m
        for (r,c) in pcells[pid]: self.pat[r*N+c]=pid
        self.placed.append(pid)
    def remove(self,pid):
        for (r,m) in placements[pid]: self.occ[r]&=~m
        for (r,c) in pcells[pid]: self.pat[r*N+c]=-1
        self.placed.remove(pid)

def greedy_fill(st,rng,order):
    n=0
    for cell in order:
        r=cell//N; c=cell%N
        if st.occ[r]>>c&1: continue
        cands=bycell[cell]; k=len(cands); s0=rng.randrange(k)
        for t in range(k):
            pid=cands[(s0+t)%k]
            if st.fits(pid):
                st.put(pid); n+=1; break
    return n

def write_sol(path, placed):
    with open(path,'w') as f:
        for pid in placed:
            f.write(' '.join('%d %d'%(r,c) for (r,c) in pcells[pid])+'\n')

if __name__=='__main__':
    tl=float(sys.argv[1]); out=sys.argv[2]; seed=int(sys.argv[3]) if len(sys.argv)>3 else 1
    t0=time.time()
    rng=random.Random(seed)
    base=list(range(N*N))
    st=State()
    greedy_fill(st,rng,base)
    print('init',len(st.placed),flush=True)
    write_sol(out,st.placed)
    best=len(st.placed)
    it=0
    while time.time()-t0<tl:
        it+=1
        # random window
        h=rng.choice([8,10,12,14,16]); w=rng.choice([8,10,12,14,16])
        r0=rng.randrange(0,N-h+1); c0=rng.randrange(0,N-w+1)
        cells=[]
        removed=[]
        seen=set()
        for r in range(r0,r0+h):
            for c in range(c0,c0+w):
                pid=st.pat[r*N+c]
                if pid>=0 and pid not in seen:
                    seen.add(pid); removed.append(pid)
                cells.append(r*N+c)
        for pid in removed: st.remove(pid)
        rng.shuffle(cells)
        added=[]
        for cell in cells:
            r=cell//N; c=cell%N
            if st.occ[r]>>c&1: continue
            cands=bycell[cell]; k=len(cands); s0=rng.randrange(k)
            for t in range(k):
                pid=cands[(s0+t)%k]
                if st.fits(pid):
                    st.put(pid); added.append(pid); break
        if len(added)<len(removed):
            for pid in added: st.remove(pid)
            for pid in removed: st.put(pid)
        else:
            if len(st.placed)>best:
                best=len(st.placed); write_sol(out,st.placed)
                print('it',it,'best',best,'t=%.1f'%(time.time()-t0),flush=True)
    print('final',len(st.placed),'best',best,'iters',it)
