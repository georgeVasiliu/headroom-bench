import sys, random
D=(7,8,9)
def build(axis, seed, nodelim=200000):
    # rows along 'axis', positions in the other two dims torus
    o=[i for i in range(3) if i!=axis]
    A,B=D[o[0]],D[o[1]]
    L=D[axis]-1  # usable length along axis, gap at axis-coord = D[axis]-1
    # position p = (u,v) with u in Z_A (o[0]), v in Z_B (o[1])
    def nb(p):
        u,v=p
        return [((u+1)%A,v),((u-1)%A,v),(u,(v+1)%B),(u,(v-1)%B)]
    # distance-2 moves with the intermediate position
    moves=[]
    for i in range(2):
        for d in (2,-2):
            moves.append((i,d))
    def mv(p,i,d):
        u,v=p
        if i==0: return ((u+d)%A,v)
        else: return (u,(v+d)%B)
    def mid(p,i,d):
        u,v=p
        if i==0: return ((u+d//2)%A,v)
        else: return (u,(v+d//2)%B)
    best=[]
    used=set()
    path=[]
    conns=[]
    rnd=random.Random(seed)
    nodes=[0]
    bestk=[0]
    bestpath=[None]
    def ok_next(p,q,i,d):
        # q must be independent from all used positions
        for w in nb(q):
            if w in used: return False
        # connector r = mid
        r=mid(p,i,d)
        if r in used: return False
        # r's perpendicular neighbours must not be in used (except p,q which are not in used yet? p is used)
        for w in nb(r):
            if w==p or w==q: continue
            if w in used: return False
        return True
    def dfs(p):
        nodes[0]+=1
        if nodes[0]>nodelim: return
        if len(path)>bestk[0]:
            bestk[0]=len(path); bestpath[0]=list(path); bestconn[0]=list(conns)
        cand=[]
        for i in range(2):
            for d in (2,-2):
                q=mv(p,i,d)
                if q in used: continue
                if ok_next(p,q,i,d): cand.append((i,d,q))
        rnd.shuffle(cand)
        for (i,d,q) in cand:
            r=mid(p,i,d)
            used.add(q); path.append(q); conns.append((i,d))
            dfs(q)
            used.discard(q); path.pop(); conns.pop()
            if nodes[0]>nodelim: return
    bestconn=[None]
    used.add((0,0)); path.append((0,0))
    dfs((0,0))
    # build the vertex path
    k=len(bestpath[0]); P=[]
    def vert(p,ax):  # position -> list of vertices along axis
        u,v=p; out=[]
        for t in range(L):
            c=[0,0,0]; c[o[0]]=u; c[o[1]]=v; c[axis]=t
            out.append(tuple(c))
        return out
    zgap=D[axis]-1
    cur=0
    for idx,p in enumerate(bestpath[0]):
        r=vert(p,axis)
        if idx%2==0:
            seq=r
        else:
            seq=r[::-1]
        P.extend(seq)
        if idx+1<k:
            i,d=bestconn[0][idx]
            m=mid(p,i,d)
            zz = D[axis]-2 if idx%2==0 else 0
            c=[0,0,0]; c[o[0]]=m[0]; c[o[1]]=m[1]; c[axis]=zz
            P.append(tuple(c))
    return P

def check(P):
    D=(7,8,9)
    pos={v:i for i,v in enumerate(P)}
    if len(pos)!=len(P): return "repeat"
    def nb(v):
        out=[]
        for k in range(3):
            for d in (1,-1):
                w=list(v); w[k]=(w[k]+d)%D[k]; out.append(tuple(w))
        return out
    for i,v in enumerate(P):
        for w in nb(v):
            j=pos.get(w)
            if j is None: continue
            if abs(j-i)!=1: return "chord %d %d"%(i,j)
        if i+1<len(P) and P[i+1] not in nb(v): return "nonadj %d"%i
    return "OK %d"%len(P)

best=None
for axis in range(3):
    for seed in range(4):
        P=build(axis,seed,60000)
        r=check(P)
        print("axis",axis,"seed",seed,"len",len(P),r)
        if r.startswith("OK") and (best is None or len(P)>len(best)): best=P
if best:
    open('/tmp/rows.txt','w').write("\n".join("%d %d %d"%v for v in best))
    print("BEST",len(best))
