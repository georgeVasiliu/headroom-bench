import random, sys
D=(7,8,9)
def nbpos(p,A,B):
    u,v=p
    return [((u+1)%A,v),((u-1)%A,v),(u,(v+1)%B),(u,(v-1)%B)]
def run(axis, seed, tries=4000):
    o=[i for i in range(3) if i!=axis]
    A,B=D[o[0]],D[o[1]]
    L=D[axis]-1
    rnd=random.Random(seed)
    bestk=0; bestchain=None; bestconn=None
    for t in range(tries):
        used=set(); chain=[]; conns=[]
        p=(rnd.randrange(A),rnd.randrange(B))
        used.add(p); chain.append(p)
        while True:
            cand=[]
            for i in range(2):
                for d in (2,-2):
                    u,v=p
                    if i==0: q=((u+d)%A,v)
                    else: q=(u,(v+d)%B)
                    if q in used: continue
                    # q independent from all used
                    ok=True
                    for w in nbpos(q,A,B):
                        if w in used: ok=False;break
                    if not ok: continue
                    # connector midpoint
                    if i==0: r=((u+d//2)%A,v)
                    else: r=(u,(v+d//2)%B)
                    if r in used: continue
                    ok=True
                    for w in nbpos(r,A,B):
                        if w==p or w==q: continue
                        if w in used: ok=False;break
                    if not ok: continue
                    # count future options for heuristic
                    cand.append((i,d,q,r))
            if not cand: break
            # heuristic: pick candidate maximizing future freedom
            if rnd.random()<0.3:
                i,d,q,r=rnd.choice(cand)
            else:
                best=None;bs=-1;bc=1
                for (i,d,q,r) in cand:
                    cnt=0
                    for i2 in range(2):
                        for d2 in (2,-2):
                            u,v=q
                            if i2==0: q2=((u+d2)%A,v)
                            else: q2=(u,(v+d2)%B)
                            if q2 in used or q2==q: continue
                            good=True
                            for w in nbpos(q2,A,B):
                                if w in used or w==q: good=False;break
                            if good: cnt+=1
                    if cnt>bs: bs=cnt;best=(i,d,q,r);bc=1
                    elif cnt==bs: bc+=1; 
                    if cnt==bs and rnd.random()<1.0/bc: best=(i,d,q,r)
                i,d,q,r=best
            used.add(q); chain.append(q); conns.append((i,d,r))
            p=q
        if len(chain)>bestk:
            bestk=len(chain); bestchain=list(chain); bestconn=list(conns)
    return axis,o,A,B,L,bestchain,bestconn

def buildPath(axis,o,L,chain,conns):
    k=len(chain); P=[]
    for idx,p in enumerate(chain):
        r=[]
        for t in range(L):
            c=[0,0,0]; c[o[0]]=p[0]; c[o[1]]=p[1]; c[axis]=t; r.append(tuple(c))
        if idx%2==0: seq=r
        else: seq=r[::-1]
        P.extend(seq)
        if idx+1<k:
            i,d,m=conns[idx]
            zz=(L-1) if idx%2==0 else 0
            c=[0,0,0]; c[o[0]]=m[0]; c[o[1]]=m[1]; c[axis]=zz
            P.append(tuple(c))
    return P

def check(P):
    pos={}
    for i,v in enumerate(P):
        if v in pos: return "repeat at %d"%i
        pos[v]=i
    def nb(v):
        out=[]
        for k in range(3):
            for d in (1,-1):
                w=list(v); w[k]=(w[k]+d)%D[k]; out.append(tuple(w))
        return out
    for i,v in enumerate(P):
        if i+1<len(P) and P[i+1] not in nb(v): return "nonadj %d"%i
        for w in nb(v):
            j=pos.get(w)
            if j is not None and abs(j-i)!=1: return "chord %d %d"%(i,j)
    return "OK %d"%len(P)

best=None;bestspec=None
for axis in range(3):
    res=run(axis,axis*7+1,3000)
    axis2,o,A,B,L,chain,conns=res
    print("axis",axis,"k",len(chain))
    P=buildPath(axis2,o,L,chain,conns)
    r=check(P)
    print("  ->",len(P),r)
    if r.startswith("OK") and (best is None or len(P)>len(best)):
        best=P;bestspec=(axis,len(chain))
if best:
    open('/tmp/rows2.txt','w').write("\n".join("%d %d %d"%v for v in best))
    print("BEST",len(best),bestspec)
