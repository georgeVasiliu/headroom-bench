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

def build(rng, mode=0, p_rand=0.0):
    cnt=[0]*N
    inpath=bytearray(N)
    s=rng.randrange(N)
    path=[s]; inpath[s]=1
    for u in nb[s]: cnt[u]+=1
    while True:
        cands=[]
        e1=path[-1]
        for u in nb[e1]:
            if not inpath[u] and cnt[u]==1: cands.append((1,u))
        if len(path)>1:
            e0=path[0]
            for u in nb[e0]:
                if not inpath[u] and cnt[u]==1: cands.append((0,u))
        if not cands: break
        if rng.random()<p_rand:
            end,u=cands[rng.randrange(len(cands))]
        else:
            scored=[]
            for end,u in cands:
                f=0
                for w in nb[u]:
                    if not inpath[w] and cnt[w]==0: f+=1
                scored.append((f,end,u))
            if mode==0: scored.sort()
            else: scored.sort(reverse=True)
            f,end,u=scored[0]
        if end==0: path.insert(0,u)
        else: path.append(u)
        inpath[u]=1
        for w in nb[u]: cnt[w]+=1
    return path

def main():
    t0=time.time()
    seed=int(sys.argv[1]) if len(sys.argv)>1 else 0
    dur=float(sys.argv[2]) if len(sys.argv)>2 else 10.0
    rng=random.Random(seed)
    best=[]
    cnt=0
    while time.time()-t0<dur:
        p=build(rng, mode=(cnt//1000)%2, p_rand=0.1*(cnt%5))
        cnt+=1
        if len(p)>len(best):
            best=p
            print('iter',cnt,'len',len(best), flush=True)
    print('final', len(best), 'iters', cnt)

main()
