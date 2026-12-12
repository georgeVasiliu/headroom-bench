import itertools, random, sys
NY,NZ=8,9
cells=[(y,z) for y in range(NY) for z in range(NZ)]
C=len(cells)
def nbrs(c):
    y,z=c
    return [((y+1)%NY,z),((y-1)%NY,z),(y,(z+1)%NZ),(y,(z-1)%NZ)]
NB=[[cells.index(n) for n in nbrs(c)] for c in cells]
EDGES=[(i,j) for i in range(C) for j in NB[i] if i<j]
def runs_of(X):
    Xs=set(X)
    if len(Xs)==7: return None
    runs=[];used=set()
    for x in sorted(Xs):
        if x in used: continue
        if (x-1)%7 in Xs and (x-1)%7 not in used: continue
        r=[x];used.add(x);cur=x
        while (cur+1)%7 in Xs and (cur+1)%7 not in used:
            cur=(cur+1)%7;r.append(cur);used.add(cur)
        runs.append(r)
    return runs
# candidate X: 4-subsets with 2 runs
CAND=[]
for X in itertools.combinations(range(7),4):
    r=runs_of(X)
    if r and len(r)==2: CAND.append(X)
CAND=[frozenset(x) for x in CAND]
print("cands",len(CAND))
# also allow 3-subsets with 2 runs (for breaking cycles)
CAND3=[]
for X in itertools.combinations(range(7),3):
    r=runs_of(X)
    if r and len(r)==2: CAND3.append(frozenset(X))
ALL=CAND+[frozenset()]+CAND3
def endslots(X):
    r=runs_of(X); d={}
    for run in r:
        if len(run)==1: vs=[run[0],run[0]]
        else: vs=[run[0],run[-1]]
        for v in vs: d[v]=d.get(v,0)+1
    return d
ES={X:endslots(X) for X in ALL if X}
def cost(ass):
    tot=0
    for i,j in EDGES:
        k=len(ass[i]&ass[j])
        if k!=1: tot+=1
    for c in range(C):
        cnt={}
        for j in NB[c]:
            for v in ass[c]&ass[j]: cnt[v]=cnt.get(v,0)+1
        e=ES.get(ass[c],{})
        for v,k in cnt.items():
            if k>e.get(v,0): tot+=k-e.get(v,0)
    return tot
def build(ass):
    # returns list of vertices or None
    links=[]
    for i,j in EDGES:
        sh=ass[i]&ass[j]
        if len(sh)!=1: return None
        v=next(iter(sh))
        ri=[k for k,r in enumerate(runs_of(ass[i])) if v in r]
        rj=[k for k,r in enumerate(runs_of(ass[j])) if v in r]
        if len(ri)!=1 or len(rj)!=1: return None
        links.append((i,ri[0],j,rj[0],v))
    # slot check
    cnt={}
    for a,ra,b,rb,v in links:
        cnt[(a,ra,v)]=cnt.get((a,ra,v),0)+1
        cnt[(b,rb,v)]=cnt.get((b,rb,v),0)+1
    for (c,r,v),k in cnt.items():
        if k>ES[ass[c]].get(v,0): return None
    nodes={}
    for c in range(C):
        for r in range(len(runs_of(ass[c]))): nodes[(c,r)]=[]
    for a,ra,b,rb,v in links:
        nodes[(a,ra)].append((b,rb,v)); nodes[(b,rb)].append((a,ra,v))
    ends=[n for n in nodes if len(nodes[n])==1]
    if len(ends)!=2: return None
    if any(len(nodes[n])>2 for n in nodes): return None
    # connected?
    seen=set();st=[ends[0]];seen.add(ends[0])
    while st:
        n=st.pop()
        for (m,_,_) in nodes[n]:
            if m not in seen: seen.add(m);st.append(m)
    if len(seen)!=len(nodes): return None
    # traverse
    path=[]
    prev=None;cur=ends[0];inval=None
    while True:
        c,r=cur
        run=runs_of(ass[c])[r]
        # determine entry value
        nb=[(m,v) for (m,_,v) in nodes[cur] if m!=prev]
        ent=None
        if prev is not None:
            for (m,_,v) in nodes[cur]:
                if m==prev: ent=v
        if len(nb)==1: ex=nb[0][1]
        elif len(nb)==0: ex=None
        else: return None
        if ent is None: order=run if ex==run[-1] else run[::-1]
        else:
            if ent==run[0]: order=run
            elif ent==run[-1]: order=run[::-1]
            else: return None
        y,z=cells[c]
        for x in order: path.append((x,y,z))
        if len(nb)==0: break
        prev=cur;cur=nb[0][0]
    return path
def check(path):
    P=set(path)
    if len(P)!=len(path): return False
    pos={v:i for i,v in enumerate(path)}
    def nb(v):
        x,y,z=v;o=[]
        for k,d in ((0,1),(0,-1),(1,1),(1,-1),(2,1),(2,-1)):
            w=list(v);w[k]=(w[k]+d)%(7,8,9)[k];o.append(tuple(w))
        return o
    for i,v in enumerate(path):
        for w in nb(v):
            if w in pos:
                j=pos[w]
                if abs(i-j)!=1: return False
        if i+1<len(path) and path[i+1] not in nb(v): return False
    return True
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 1)
best=None
for trial in range(60):
    ass=[random.choice(CAND) for _ in range(C)]
    cur=cost(ass)
    T=2.0
    for it in range(200000):
        c=random.randrange(C)
        old=ass[c]
        new=random.choice(CAND+CAND3)
        ass[c]=new
        nc=cost(ass)
        if nc<=cur or random.random()<0.002:
            cur=nc
        else:
            ass[c]=old
        if cur==0:
            p=build(ass)
            if p is not None:
                print("FOUND",len(p),"trial",trial,"it",it)
                if check(p):
                    with open('/work/cell.txt','w') as f:
                        for v in p: f.write("%d %d %d\n"%v)
                    print("VALID",len(p));sys.exit(0)
    print("trial",trial,"cost",cur,flush=True)
print("none")
