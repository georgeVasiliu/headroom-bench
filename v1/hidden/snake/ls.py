# induced path in torus Z7xZ8xZ9: random greedy, and truncate-and-regrow local search (both ends)
import sys, random, time
from collections import deque
D=(7,8,9); NV=7*8*9
def idx(x,y,z): return (x*8+y)*9+z
def coords(v): return (v//72,(v//9)%8,v%9)
NB=[]
for v in range(NV):
    x,y,z=coords(v)
    NB.append([idx((x+1)%7,y,z),idx((x-1)%7,y,z),idx(x,(y+1)%8,z),idx(x,(y-1)%8,z),idx(x,y,(z+1)%9),idx(x,y,(z-1)%9)])
class S:
    def __init__(s,start):
        s.p=deque([start]); s.inp=[False]*NV; s.cnt=[0]*NV
        s.inp[start]=True
        for w in NB[start]: s.cnt[w]+=1
    def ext(s,end):
        h=s.p[-1] if end else s.p[0]
        return [w for w in NB[h] if not s.inp[w] and s.cnt[w]==1]
    def push(s,end,w):
        if end: s.p.append(w)
        else: s.p.appendleft(w)
        s.inp[w]=True
        for u in NB[w]: s.cnt[u]+=1
    def pop(s,end):
        w=s.p.pop() if end else s.p.popleft()
        s.inp[w]=False
        for u in NB[w]: s.cnt[u]-=1
    def grow(s,rnd,smart):
        alive=[True,True]
        while alive[0] or alive[1]:
            end=rnd.randrange(2)
            if not alive[end]: end=1-end
            c=s.ext(end)
            if not c: alive[end]=False; continue
            if smart and len(c)>1:
                # prefer the move that newly blocks the fewest free vertices (free = not in path, cnt==0)
                sc=[]
                for w in c:
                    k=sum(1 for u in NB[w] if not s.inp[u] and s.cnt[u]==0)
                    sc.append((k+rnd.random()*smart,w))
                w=min(sc)[1]
            else: w=rnd.choice(c)
            s.push(end,w)
def greedy(seed,budget,smart):
    rnd=random.Random(seed); best=0; bp=None; t0=time.process_time(); n=0
    while time.process_time()-t0<budget:
        s=S(rnd.randrange(NV)); s.grow(rnd,smart); n+=1
        if len(s.p)>best: best=len(s.p); bp=list(s.p)
    return best,bp,n
def ls(seed,budget,smart,start=None):
    rnd=random.Random(seed); t0=time.process_time()
    if start is None:
        s=S(rnd.randrange(NV)); s.grow(rnd,smart)
    else:
        s=S(start[0])
        for w in start[1:]: s.push(1,w)
    best=len(s.p); bp=list(s.p); it=0
    while time.process_time()-t0<budget:
        it+=1
        old=list(s.p); L=len(old)
        end=rnd.randrange(2)
        k=min(L-1,1+int(rnd.expovariate(1/8.0)))
        for _ in range(k): s.pop(end)
        if rnd.random()<0.3:
            k2=min(len(s.p)-1,1+int(rnd.expovariate(1/4.0)))
            for _ in range(k2): s.pop(1-end)
        s.grow(rnd,smart)
        if len(s.p)>=L - (1 if rnd.random()<0.02 else 0):
            if len(s.p)>best: best=len(s.p); bp=list(s.p)
        else:
            s=S(old[0])
            for w in old[1:]: s.push(1,w)
    return best,bp,it
def dump(bp,fn):
    open(fn,'w').write('\n'.join('%d %d %d'%coords(v) for v in bp)+'\n')
if __name__=='__main__':
    mode=sys.argv[1]; seed=int(sys.argv[2]); budget=float(sys.argv[3]); smart=float(sys.argv[4])
    if mode=='greedy': b,bp,n=greedy(seed,budget,smart)
    else: b,bp,n=ls(seed,budget,smart)
    print(mode,seed,smart,'best',b,'n',n); dump(bp,f'snake/out_{mode}_{seed}_{smart}.txt')
