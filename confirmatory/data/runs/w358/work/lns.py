import random, sys, time

D=(7,8,9); N=504
def idx(x,y,z): return (x*8+y)*9+z
nb=[None]*N
nbs=[None]*N
for x in range(7):
  for y in range(8):
    for z in range(9):
      v=idx(x,y,z); L=[]
      for d in (1,-1):
        L.append(idx((x+d)%7,y,z)); L.append(idx(x,(y+d)%8,z)); L.append(idx(x,y,(z+d)%9))
      nb[v]=L; nbs[v]=set(L)

def write_sol(path, fn):
    with open(fn,'w') as f:
        for v in path:
            f.write('%d %d %d\n'%(v//72,(v//9)%8,v%9))

def valid(path,cnt):
    L=len(path)
    if len(set(path))!=L: return False
    s=0
    for v in path: s+=cnt[v]
    if s!=2*(L-1): return False
    for i in range(L-1):
        if path[i+1] not in nbs[path[i]]: return False
    return True

def make_state(path):
    cnt=[0]*N; inp=bytearray(N)
    for v in path:
        inp[v]=1
        for w in nb[v]: cnt[w]+=1
    return cnt,inp

def grow(path,cnt,inp,rng,p_rand,tie):
    while True:
        cands=[]
        e1=path[-1]
        for u in nb[e1]:
            if not inp[u] and cnt[u]==1: cands.append((1,u))
        if len(path)>1:
            e0=path[0]
            for u in nb[e0]:
                if not inp[u] and cnt[u]==1: cands.append((0,u))
        if not cands: return
        if rng.random()<p_rand:
            end,u=cands[rng.randrange(len(cands))]
        else:
            scored=[]
            for end,u in cands:
                f=0
                for w in nb[u]:
                    if not inp[w] and cnt[w]==0: f+=1
                scored.append((f,end,u))
            scored.sort()
            k=min(tie,len(scored))
            f,end,u=scored[rng.randrange(k)]
        if end==0: path.insert(0,u)
        else: path.append(u)
        inp[u]=1
        for w in nb[u]: cnt[w]+=1

def connect(A,B,cnt,inp,rng,budget):
    """state cnt/inp corresponds to A+B. Find induced chain from A[-1] to B[0].
    Returns (fullpath) with state updated, or None."""
    w=B[0]
    inp[w]=0
    for x in nb[w]: cnt[x]-=1
    need = 1 if len(B)>1 else 0
    nbrs_w = nbs[w]
    u=A[-1]
    best=[None]
    nodes=[0]
    chain=[]
    def addv(v):
        inp[v]=1
        for x in nb[v]: cnt[x]+=1
    def remv(v):
        inp[v]=0
        for x in nb[v]: cnt[x]-=1
    def rec(c):
        nodes[0]+=1
        if nodes[0]>budget: return True
        if cnt[w]==need+1 and c in nbrs_w:
            if best[0] is None or len(chain)>len(best[0]):
                best[0]=list(chain)
        cands=[]
        for v in nb[c]:
            if not inp[v] and cnt[v]==1:
                f=0
                for t in nb[v]:
                    if not inp[t] and cnt[t]==0: f+=1
                cands.append((f+rng.random()*0.5,v))
        cands.sort()
        for _,v in cands:
            addv(v); chain.append(v)
            ab=rec(v)
            chain.pop(); remv(v)
            if ab: return True
        return False
    old=sys.getrecursionlimit()
    sys.setrecursionlimit(5000)
    try:
        rec(u)
    finally:
        sys.setrecursionlimit(old)
        # restore w and clear any leftover chain marks
        for v in chain:
            if inp[v]: remv(v)
        chain.clear()
        inp[w]=1
        for x in nb[w]: cnt[x]+=1
    if best[0] is None:
        return None
    ch=best[0]
    for v in ch:
        inp[v]=1
        for x in nb[v]: cnt[x]+=1
    return A+ch+[w]+B[1:]

def main():
    t0=time.time()
    seed=int(sys.argv[1]) if len(sys.argv)>1 else 0
    dur=float(sys.argv[2]) if len(sys.argv)>2 else 10.0
    out=sys.argv[3] if len(sys.argv)>3 else 'solution.txt'
    rng=random.Random(seed)
    best=[]
    for _ in range(200):
        path=[rng.randrange(N)]
        cnt,inp=make_state(path)
        grow(path,cnt,inp,rng,0.2,2)
        if len(path)>len(best): best=path
    write_sol(best,out)
    print('init',len(best),flush=True)
    cur=list(best); cnt,inp=make_state(cur)
    it=0; acc=0; conn=0
    while time.time()-t0<dur:
        it+=1
        L=len(cur)
        if L<3:
            cur=[rng.randrange(N)]; cnt,inp=make_state(cur)
            grow(cur,cnt,inp,rng,0.2,2)
            continue
        cnt2=cnt.copy(); inp2=inp.copy()
        typ=rng.random()
        if typ<0.45:
            k=rng.randrange(1,min(L,rng.choice([2,3,5,8,13,21,34,55,L]))+1)
            if rng.random()<0.5:
                newpath=cur[k:]; rem=cur[:k]
            else:
                newpath=cur[:L-k]; rem=cur[L-k:]
            for v in rem:
                inp2[v]=0
                for x in nb[v]: cnt2[x]-=1
            grow(newpath,cnt2,inp2,rng,rng.choice([0.0,0.05,0.1,0.2,0.4]),rng.choice([1,2,3]))
        else:
            i=rng.randrange(0,L-1)
            j=min(L,i+rng.randrange(1,rng.choice([2,3,5,8,13,21,34])+1))
            A=cur[:i]; B=cur[j:]; chunk=cur[i:j]
            for v in chunk:
                inp2[v]=0
                for x in nb[v]: cnt2[x]-=1
            if not A or not B:
                if not A and not B: continue
                newpath=A if not B else B
                grow(newpath,cnt2,inp2,rng,rng.choice([0.0,0.05,0.1,0.2]),rng.choice([1,2,3]))
            else:
                np2=connect(A,B,cnt2,inp2,rng,rng.choice([50,200,600]))
                if np2 is None: continue
                conn+=1
                newpath=np2
                grow(newpath,cnt2,inp2,rng,rng.choice([0.0,0.05,0.1,0.2]),rng.choice([1,2,3]))
        if len(newpath)>=len(cur):
            acc+=1
            cur=newpath; cnt,inp=cnt2,inp2
            if len(newpath)>len(best):
                if not valid(newpath,cnt):
                    print('INVALID internal', len(newpath)); 
                    cur=list(best); cnt,inp=make_state(cur); continue
                best=list(newpath)
                write_sol(best,out)
                print('it',it,'len',len(best),'%.1f'%(time.time()-t0),'acc',acc,'conn',conn,flush=True)
        elif rng.random()<0.01:
            cur=newpath; cnt,inp=cnt2,inp2
    write_sol(best,out)
    print('final',len(best),'iters',it,'acc',acc,'conn',conn)

main()
