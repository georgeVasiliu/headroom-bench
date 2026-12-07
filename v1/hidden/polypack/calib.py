import sys, random, time
import numpy as np
sys.path.insert(0,'polypack'); from explore import orients
PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
N=int(sys.argv[2])
O=orients(PIECE)
PL=[]
for o in O:
    w=max(x for x,y in o)+1; h=max(y for x,y in o)+1
    for x in range(N-w+1):
        for y in range(N-h+1): PL.append(tuple((x+px)*N+(y+py) for px,py in o))
BY=[[] for _ in range(N*N)]
for i,p in enumerate(PL):
    for c in p: BY[c].append(i)
def greedy(rnd,occ=None,chosen=None):
    occ=occ if occ is not None else [False]*(N*N); chosen=chosen if chosen is not None else []
    idx=list(range(len(PL))); rnd.shuffle(idx)
    for i in idx:
        p=PL[i]
        if not any(occ[c] for c in p):
            for c in p: occ[c]=True
            chosen.append(i)
    return occ,chosen
def ls(budget,seed):
    rnd=random.Random(seed); occ,ch=greedy(rnd); best=len(ch); t0=time.process_time(); it=0
    while time.process_time()-t0<budget:
        it+=1
        # remove pieces near a random cell, refill greedily (local placements only)
        cx,cy=rnd.randrange(N),rnd.randrange(N); r=rnd.choice((2,3,4))
        rem=[i for i in ch if any(abs(c//N-cx)<=r and abs(c%N-cy)<=r for c in PL[i])]
        if not rem: continue
        keep=[i for i in ch if i not in set(rem)]
        occ2=occ[:]
        for i in rem:
            for c in PL[i]: occ2[c]=False
        cand=set()
        for i in rem:
            for c in PL[i]: cand.update(BY[c])
        # also placements touching nearby free cells
        cand=list(cand); rnd.shuffle(cand); new=[]
        for i in cand:
            p=PL[i]
            if not any(occ2[c] for c in p):
                for c in p: occ2[c]=True
                new.append(i)
        if len(new)>=len(rem):
            occ=occ2; ch=keep+new
            if len(ch)>best: best=len(ch)
    return best,ch,it
def dump(ch,fn):
    with open(fn,'w') as f:
        for i in ch: f.write(' '.join('%d %d'%(c//N,c%N) for c in PL[i])+'\n')
mode=sys.argv[1]
if mode=='greedy':
    rnd=random.Random(1); b=max(len(greedy(rnd)[1]) for _ in range(20)); print('greedy best of 20',b,'UB',N*N//7)
elif mode=='ls':
    b,ch,it=ls(float(sys.argv[3]),1); print('ls',b,'iters',it,'UB',N*N//7); dump(ch,'polypack/out_ls.txt')
elif mode=='milp':
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix
    A=lil_matrix((N*N,len(PL)))
    for i,p in enumerate(PL):
        for c in p: A[c,i]=1
    t=time.time()
    res=milp(c=-np.ones(len(PL)),constraints=LinearConstraint(A.tocsr(),-np.inf,1),integrality=np.ones(len(PL)),bounds=Bounds(0,1),options={'time_limit':float(sys.argv[3]),'disp':False})
    print('milp status',res.status,res.message,'obj',None if res.x is None else int(round(res.x.sum())),'time',time.time()-t, 'UB',N*N//7)
    if res.x is not None: dump([i for i in range(len(PL)) if res.x[i]>0.5],'polypack/out_milp.txt')
