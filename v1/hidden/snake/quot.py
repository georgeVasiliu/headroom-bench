# snake via symmetry: induced cycle in the quotient torus G/<t>, lifted to G, minus one vertex.
import sys, random, time
from collections import deque
D=(7,8,9)
def idx(x,y,z): return (x*8+y)*9+z
def coords(v): return (v//72,(v//9)%8,v%9)
NVG=504
NBG=[]
for v in range(NVG):
    x,y,z=coords(v)
    NBG.append([idx((x+1)%7,y,z),idx((x-1)%7,y,z),idx(x,(y+1)%8,z),idx(x,(y-1)%8,z),idx(x,y,(z+1)%9),idx(x,y,(z-1)%9)])
def quotient(t):
    orb=[-1]*NVG; reps=[]
    for v in range(NVG):
        if orb[v]<0:
            w=v
            while orb[w]<0:
                orb[w]=len(reps); x,y,z=coords(w); w=idx((x+t[0])%7,(y+t[1])%8,(z+t[2])%9)
            reps.append(v)
    NB=[sorted(set(orb[u] for u in NBG[r])) for r in reps]
    ok=all(len(n)==6 and i not in n for i,n in enumerate(NB))
    return orb,reps,NB,ok
def check_path(P):
    pos={v:i for i,v in enumerate(P)}
    if len(pos)!=len(P): return False
    for i,v in enumerate(P):
        if i+1<len(P) and P[i+1] not in NBG[v]: return False
        for u in NBG[v]:
            if u in pos and abs(pos[u]-i)!=1: return False
    return True
def lift(cyc,orb):
    # cyc: list of quotient vertices forming an induced cycle. Return longest induced path in G from lifted set.
    S=set(cyc); L=[v for v in range(NVG) if orb[v] in S]; Ls=set(L)
    # traverse component from L[0]
    start=L[0]; path=[start]; prev=None; cur=start
    while True:
        nx=[u for u in NBG[cur] if u in Ls and u!=prev]
        if len(nx)!=(2 if prev is None else 1): return None
        prev,cur=cur,nx[0]
        if cur==start: break
        path.append(cur)
    return path[:-1]     # drop one vertex of the lifted cycle -> induced path
def search(t,budget,seed):
    orb,reps,NB,ok=quotient(t)
    if not ok: return 0,None
    NV=len(reps); rnd=random.Random(seed)
    inp=[False]*NV; cnt=[0]*NV; p=deque()
    def push(end,w):
        (p.append if end else p.appendleft)(w); inp[w]=True
        for u in NB[w]: cnt[u]+=1
    def pop(end):
        w=p.pop() if end else p.popleft(); inp[w]=False
        for u in NB[w]: cnt[u]-=1
    def grow():
        alive=[True,True]
        while alive[0] or alive[1]:
            end=rnd.randrange(2)
            if not alive[end]: end=1-end
            h=p[-1] if end else p[0]
            c=[w for w in NB[h] if not inp[w] and cnt[w]==1]
            if not c: alive[end]=False; continue
            push(end,rnd.choice(c))
    def closable():
        # connector w adjacent to exactly both ends
        if len(p)<4: return None
        a,b=p[0],p[-1]
        for w in NB[a]:
            if not inp[w] and cnt[w]==2 and w in NB[b]: return w
        return None
    push(1,rnd.randrange(NV)); grow()
    best=0; bestpath=None; t0=time.process_time(); it=0
    while time.process_time()-t0<budget:
        it+=1
        old=list(p); L=len(old); end=rnd.randrange(2)
        for _ in range(min(L-1,1+int(rnd.expovariate(1/6.0)))): pop(end)
        if rnd.random()<0.3:
            for _ in range(min(len(p)-1,1+int(rnd.expovariate(1/3.0)))): pop(1-end)
        grow()
        if len(p)>=L-(1 if rnd.random()<0.05 else 0):
            # try to close (also after trimming a few from the tail end)
            if (len(p)+1)*(NVG//NV)-1>best:
                keep=list(p)
                for trim in range(8):
                    w=closable()
                    if w is not None:
                        P=lift(list(p)+[w],orb)
                        if P and len(P)>best and check_path(P):
                            best=len(P); bestpath=P
                        break
                    if len(p)>5 and (len(p))*(NVG//NV)-1>best: pop(trim%2)
                    else: break
                while len(p)>0: pop(1)
                for w in keep: push(1,w)
        else:
            while len(p)>0: pop(1)
            for w in old: push(1,w)
        if it%20000==0:      # restart
            while len(p)>0: pop(1)
            push(1,rnd.randrange(NV)); grow()
    return best,bestpath
if __name__=='__main__':
    budget=float(sys.argv[1]); seed=int(sys.argv[2])
    T=[tuple(map(int,a.split(','))) for a in sys.argv[3:]]
    if not T:
        seen=set()
        for v in range(1,NVG):
            t=coords(v); orb,reps,NB,ok=quotient(t)
            key=tuple(orb)
            if ok and key not in seen and len(reps)>=20: seen.add(key); T.append(t)
        print(len(T),'subgroups')
    for t in T:
        b,P=search(t,budget,seed); print(t,'best',b,flush=True)
        if P: open('snake/out_quot_%d_%d_%d.txt'%t,'w').write('\n'.join('%d %d %d'%coords(v) for v in P)+'\n')
