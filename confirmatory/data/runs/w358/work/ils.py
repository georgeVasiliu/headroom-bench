import random, sys, time

D=(7,8,9)
N=504
def idx(x,y,z): return (x*8+y)*9+z
nb=[None]*N
for x in range(7):
  for y in range(8):
    for z in range(9):
      v=idx(x,y,z)
      L=[]
      for d in (1,-1):
        L.append(idx((x+d)%7,y,z)); L.append(idx(x,(y+d)%8,z)); L.append(idx(x,y,(z+d)%9))
      nb[v]=L

def grow(path, cnt, inpath, rng, p_rand=0.1, tie=1):
    while True:
        cands=[]
        e1=path[-1]
        for u in nb[e1]:
            if not inpath[u] and cnt[u]==1: cands.append((1,u))
        if len(path)>1:
            e0=path[0]
            for u in nb[e0]:
                if not inpath[u] and cnt[u]==1: cands.append((0,u))
        if not cands: return
        if rng.random()<p_rand:
            end,u=cands[rng.randrange(len(cands))]
        else:
            scored=[]
            for end,u in cands:
                f=0
                for w in nb[u]:
                    if not inpath[w] and cnt[w]==0: f+=1
                scored.append((f,end,u))
            scored.sort()
            k=min(tie,len(scored))
            f,end,u=scored[rng.randrange(k)]
        if end==0: path.insert(0,u)
        else: path.append(u)
        inpath[u]=1
        for w in nb[u]: cnt[w]+=1

def make_state(path):
    cnt=[0]*N; inpath=bytearray(N)
    for v in path:
        inpath[v]=1
        for w in nb[v]: cnt[w]+=1
    return cnt,inpath

def main():
    t0=time.time()
    seed=int(sys.argv[1]) if len(sys.argv)>1 else 0
    dur=float(sys.argv[2]) if len(sys.argv)>2 else 10.0
    rng=random.Random(seed)
    best=[]
    # initial greedy restarts
    for _ in range(50):
        path=[rng.randrange(N)]
        cnt,inpath=make_state(path)
        grow(path,cnt,inpath,rng,0.2,2)
        if len(path)>len(best): best=path
    cur=list(best)
    cnt,inpath=make_state(cur)
    it=0
    while time.time()-t0<dur:
        it+=1
        # ruin
        L=len(cur)
        k=rng.randrange(1, min(L, rng.choice([2,3,5,8,12,20,40,L]))+1)
        end=rng.randrange(2)
        newpath = cur[k:] if end==0 else cur[:L-k]
        if not newpath: 
            newpath=[rng.randrange(N)]
        cnt2,inpath2=make_state(newpath)
        p_rand = rng.choice([0.0,0.05,0.1,0.2,0.4])
        grow(newpath,cnt2,inpath2,rng,p_rand,rng.choice([1,2,3]))
        if len(newpath)>=len(cur):
            cur=newpath; cnt,inpath=cnt2,inpath2
            if len(newpath)>len(best):
                best=list(newpath)
                print('it',it,'len',len(best),'%.1f'%(time.time()-t0), flush=True)
        else:
            # occasionally accept worse to diversify
            if rng.random()<0.02:
                cur=newpath; cnt,inpath=cnt2,inpath2
    print('final',len(best),'iters',it)
    with open('best.txt','w') as f:
        for v in best:
            f.write('%d %d %d\n'%(v//72,(v//9)%8,v%9))
main()
