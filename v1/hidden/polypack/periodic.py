# periodic tilings (area-14 skew tori) clipped to the N x N board, best over lattices/offsets, then LS polish
import sys, time, random
sys.argv=[sys.argv[0],'none',sys.argv[1]]+sys.argv[2:]
sys.path.insert(0,'polypack')
import calib as cb
from skew import tiling
N=cb.N; IDX={p:i for i,p in enumerate(cb.PL)}
best=(0,None)
for b in (1,2,7,14):
    a=14//b
    for s in range(a):
        r,sol=tiling(a,s,b,40000)
        if not r: continue
        for ox in range(a):
            for oy in range(b):
                ch=[]
                for o,(x0,y0) in sol:
                    for k in range(-N,N+1):
                        for j in range(-2*N//a-2,2*N//a+3):
                            X=x0+ox+j*a+k*s; Y=y0+oy+k*b
                            cells=[(X+px,Y+py) for px,py in o]
                            if all(0<=u<N and 0<=v<N for u,v in cells):
                                ch.append(IDX[tuple(u*N+v for u,v in cells)])
                assert len({c for i in ch for c in cb.PL[i]})==7*len(ch)
                if len(ch)>best[0]: best=(len(ch),ch,(a,s,b,ox,oy))
print('best clipped periodic',best[0],best[2],'UB',N*N//7)
# greedy fill of the remaining boundary + LS
rnd=random.Random(1); occ=[False]*(N*N)
for i in best[1]:
    for c in cb.PL[i]: occ[c]=True
occ,ch=cb.greedy(rnd,occ,list(best[1])); print('after greedy fill',len(ch))
budget=float(sys.argv[3]) if len(sys.argv)>3 else 0
if budget:
    # reuse LS loop from calib with a given start
    t0=time.process_time(); bestn=len(ch); it=0
    while time.process_time()-t0<budget:
        it+=1
        # focus on boundary band
        side=rnd.randrange(4); t=rnd.randrange(N); dpt=rnd.randrange(0,5)
        cx,cy=[(dpt,t),(N-1-dpt,t),(t,dpt),(t,N-1-dpt)][side]; r=rnd.choice((2,3,4))
        rem=[i for i in ch if any(abs(c//N-cx)<=r and abs(c%N-cy)<=r for c in cb.PL[i])]
        if not rem: continue
        rs=set(rem); keep=[i for i in ch if i not in rs]; occ2=occ[:]
        for i in rem:
            for c in cb.PL[i]: occ2[c]=False
        cand=set()
        for x in range(max(0,cx-r-3),min(N,cx+r+4)):
            for y in range(max(0,cy-r-3),min(N,cy+r+4)):
                if not occ2[x*N+y]: cand.update(cb.BY[x*N+y])
        cand=list(cand); rnd.shuffle(cand); new=[]
        for i in cand:
            p=cb.PL[i]
            if not any(occ2[c] for c in p):
                for c in p: occ2[c]=True
                new.append(i)
        if len(new)>=len(rem):
            occ=occ2; ch=keep+new; bestn=max(bestn,len(ch))
    print('after boundary LS',len(ch),'iters',it)
cb.dump(ch,'polypack/out_periodic_%d.txt'%N)
