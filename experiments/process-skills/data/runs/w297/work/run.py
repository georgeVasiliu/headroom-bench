import random, time, sys
from lib import build, to_text
n,M,C = build((7,8,9))
pc=int.bit_count
rng=random.Random(12345)
t0=time.time(); TL=float(sys.argv[1])
best=[]

def grow(path, mode):
    cur=path[-1]; vis=0; forb=0
    for v in path: vis |= 1<<v
    for i,v in enumerate(path):
        if i < len(path)-1: forb |= M[v]
    while True:
        cand = M[cur] & ~forb & ~vis
        if not cand: return path
        bs=None; bi=-1; c=cand
        while c:
            b=c&-c; i=b.bit_length()-1; c^=b
            if mode==0: sc = -pc(M[i]&~forb&~vis)
            elif mode==1: sc = pc(M[i]&~forb&~vis)
            else: sc = -pc(M[i]&~forb&~vis)*rng.random()
            sc += rng.random()*0.5
            if bs is None or sc>bs: bs=sc; bi=i
        path.append(bi); forb |= M[cur]; vis |= 1<<bi; cur=bi
    return path

# initial random restarts
while time.time()-t0 < TL*0.35:
    p = grow([rng.randrange(n)], rng.randrange(3))
    if len(p)>len(best):
        best=p[:]; open('solution.txt','w').write(to_text(best,C))
        print("init",len(best),round(time.time()-t0,1),flush=True)
print("phase2",flush=True)
it=0
while time.time()-t0 < TL:
    it+=1
    L = len(best)
    k = rng.randrange(max(1,L-40), L+1)
    base = best[:k] if rng.random()<0.7 else best[:k][::-1]
    if rng.random()<0.05:
        base=[rng.randrange(n)]
    p = grow(base, rng.randrange(3))
    if len(p)>len(best):
        best=p[:]; open('solution.txt','w').write(to_text(best,C))
        print("imp",len(best),round(time.time()-t0,1),flush=True)
print("final",len(best),"iters",it)
