# sqpack: randomised restarts of valley-filling DFS with node limits and waste bound
import sys, time, random
import os
N=int(os.environ.get("SQN","45")); SM=int(os.environ.get("SQM","22"))
sys.setrecursionlimit(10000)
class TO(Exception): pass
def run(budget,seed,node_limit=30000,target_slack=0):
    rnd=random.Random(seed); gbest=[int(sys.argv[4]) if len(sys.argv)>4 else N*N+1,None]; t0=time.process_time(); restarts=0
    while time.process_time()-t0<budget:
        restarts+=1
        h=[0]*N; used=[False]*(SM+1); placed=[]; nodes=[0]
        def rec(waste):
            nodes[0]+=1
            if nodes[0]>node_limit: raise TO()
            if waste>=gbest[0]: return
            m=min(h)
            if m>=N:
                gbest[0]=waste; gbest[1]=list(placed)
                print('area',N*N-waste,'t',round(time.process_time()-t0,1),'restart',restarts,flush=True); return
            x0=h.index(m); x1=x0
            while x1<N and h[x1]==m: x1+=1
            w=x1-x0
            lw=h[x0-1] if x0>0 else N; rw=h[x1] if x1<N else N
            wall=min(lw,rw); room=N-m
            cands=[s for s in range(min(w,room,SM),0,-1) if not used[s]]
            # preference: exact fit to width first, then squares matching a wall height, then random-biased large
            def key(s):
                k=rnd.random()*0.6
                if s==w: k-=3
                if m+s==lw or m+s==rw: k-=1.5
                return k-s/22.0
            cands.sort(key=key)
            for s in cands[:6]:
                opts=[x0] if s==w else ([x0,x1-s] if rnd.random()<0.5 else [x1-s,x0])
                if s!=w and lw<rw: opts=[x0,x1-s]
                for xa in opts:
                    used[s]=True; placed.append((xa,m,s))
                    for i in range(xa,xa+s): h[i]=m+s
                    rec(waste)
                    for i in range(xa,xa+s): h[i]=m
                    placed.pop(); used[s]=False
            add=w*(wall-m)
            if waste+add<gbest[0]:
                for i in range(x0,x1): h[i]=wall
                rec(waste+add)
                for i in range(x0,x1): h[i]=m
        try: rec(0)
        except TO: pass
    return gbest,restarts
if __name__=='__main__':
    seed=int(sys.argv[1]); budget=float(sys.argv[2]); nl=int(sys.argv[3]) if len(sys.argv)>3 else 30000
    best,r=run(budget,seed,nl)
    print('best area',N*N-best[0],'restarts',r)
    if best[1]: open(f"sqpack/out_bb3_{seed}.txt",'w').write('\n'.join('%d %d %d'%t for t in best[1])+'\n')
