# sqpack: skyline-valley branch & bound minimising waste. Lowest (leftmost) valley: place an unused
# square at its left or right corner, or fill the valley up to its lower wall as waste.
import sys, time, random
N=45; SM=22
sys.setrecursionlimit(10000)
def solve(budget,seed,first_big=None):
    rnd=random.Random(seed)
    h=[0]*N; used=[False]*(SM+1); placed=[]
    best=[N*N+1,None]; t0=time.process_time(); nodes=[0]
    class TO(Exception): pass
    def rec(waste):
        nodes[0]+=1
        if nodes[0]%2000==0 and time.process_time()-t0>budget: raise TO()
        if waste>=best[0]: return
        m=min(h)
        if m>=N:
            best[0]=waste; best[1]=list(placed); print('waste',waste,'area',N*N-waste,'t',round(time.process_time()-t0,1),flush=True); return
        x0=h.index(m); x1=x0
        while x1<N and h[x1]==m: x1+=1
        w=x1-x0
        lw=h[x0-1] if x0>0 else N; rw=h[x1] if x1<N else N
        wall=min(lw,rw)
        room=N-m
        cands=[s for s in range(min(w,room,SM),0,-1) if not used[s]]
        # try squares, biggest first (slightly randomised), left corner then right corner
        if len(cands)>2 and rnd.random()<0.3:
            i=rnd.randrange(len(cands)-1); cands[i],cands[i+1]=cands[i+1],cands[i]
        for s in cands:
            for xa in ((x0,) if s==w else (x0,x1-s)):
                used[s]=True; placed.append((xa,m,s))
                for i in range(xa,xa+s): h[i]=m+s
                rec(waste)
                for i in range(xa,xa+s): h[i]=m
                placed.pop(); used[s]=False
        # waste: raise valley to the lower wall
        add=w*(wall-m)
        if waste+add<best[0]:
            for i in range(x0,x1): h[i]=wall
            rec(waste+add)
            for i in range(x0,x1): h[i]=m
    try: rec(0)
    except TO: pass
    return best,nodes[0]
if __name__=='__main__':
    seed=int(sys.argv[1]); budget=float(sys.argv[2])
    best,n=solve(budget,seed)
    print('best area',N*N-best[0],'nodes',n)
    open(f'sqpack/out_bb_{seed}.txt','w').write('\n'.join('%d %d %d'%t for t in best[1])+'\n')
