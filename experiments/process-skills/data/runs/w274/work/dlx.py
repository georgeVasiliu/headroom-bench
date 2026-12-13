import sys, time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        for v in (cur,[(-x,y) for x,y in cur]):
            mx=min(c[0] for c in v); my=min(c[1] for c in v)
            s.add(tuple(sorted((x-mx,y-my) for x,y in v)))
    return sorted(s)
OR=orients()

def solve(cells, holes, timelimit=60.0):
    cells=sorted(cells); n=len(cells); idx={c:i for i,c in enumerate(cells)}
    pls=[]
    for o in OR:
        w=max(c[0] for c in o); h=max(c[1] for c in o)
        xs=[c[0] for c in cells]; ys=[c[1] for c in cells]
        for dx in range(min(xs), max(xs)-w+1):
            for dy in range(min(ys), max(ys)-h+1):
                cc=[(x+dx,y+dy) for x,y in o]
                if all(c in idx for c in cc):
                    pls.append(tuple(sorted(idx[c] for c in cc)))
    pls=sorted(set(pls))
    nrow=len(pls); ncol=n
    # DLX arrays: 0..ncol-1 col headers, ncol = root
    # node structure: L,R,U,D,C,ROW
    N=ncol+1+nrow*7
    L=[0]*N; R=[0]*N; U=[0]*N; D=[0]*N; C=[0]*N; ROW=[-1]*N
    size=[0]*ncol
    root=ncol
    # init headers
    for i in range(ncol+1):
        L[i]=i-1 if i>0 else ncol; R[i]=i+1 if i<ncol else 0
        U[i]=i; D[i]=i
    R[ncol]=0; L[0]=ncol
    # fix: header chain 0..ncol where root=0? Use root=0 and headers 1..ncol
    # redo cleanly
    N=ncol+1+nrow*7
    L=[0]*N; R=[0]*N; U=[0]*N; D=[0]*N; C=[0]*N; ROW=[-1]*N
    size=[0]*(ncol+1)
    root=0
    for i in range(ncol+1):
        L[i]=(i-1)%(ncol+1); R[i]=(i+1)%(ncol+1); U[i]=i; D[i]=i; C[i]=i
    nxt=ncol+1
    for r,p in enumerate(pls):
        first=-1
        for c in p:
            node=nxt; nxt+=1
            C[node]=c; ROW[node]=r
            # insert above column c (at bottom)
            U[node]=U[c]; D[node]=c; D[U[c]]=node; U[c]=node
            size[c]+=1
            if first<0: first=node; L[node]=node; R[node]=node
            else:
                L[node]=L[first]; R[node]=first; R[L[first]]=node; L[first]=node
    res=[]; t0=time.time(); holes_left=[holes]
    sys.setrecursionlimit(100000)
    def cover(c):
        R[L[c]]=R[c]; L[R[c]]=L[c]
        i=D[c]
        while i!=c:
            j=R[i]
            while j!=i:
                D[U[j]]=D[j]; U[D[j]]=U[j]; size[C[j]]-=1
                j=R[j]
            i=D[i]
    def uncover(c):
        i=U[c]
        while i!=c:
            j=L[i]
            while j!=i:
                size[C[j]]+=1; D[U[j]]=j; U[D[j]]=j
                j=L[j]
            i=U[i]
        R[L[c]]=c; L[R[c]]=c
    def go(left):
        if time.time()-t0>timelimit: raise TimeoutError
        if R[root]==root:
            return holes_left[0]==0 and left==0
        # choose min column
        c=R[root]; best=size[c]; bc=c
        while c!=root:
            if size[c]<best: best=size[c]; bc=c
            c=R[c]
        c=bc
        if best==0:
            if holes_left[0]>0:
                holes_left[0]-=1
                cover(c)
                if go(left): return True
                uncover(c)
                holes_left[0]+=1
            return False
        cover(c)
        i=D[c]
        while i!=c:
            r=ROW[i]
            res.append(r)
            j=R[i]
            while j!=i:
                cover(C[j]); j=R[j]
            if go(left-1): return True
            res.pop()
            j=L[i]
            while j!=i:
                uncover(C[j]); j=L[j]
            i=D[i]
        uncover(c)
        if holes_left[0]>0:
            holes_left[0]-=1
            cover(c)
            if go(left): return True
            uncover(c)
            holes_left[0]+=1
        return False
    try:
        ok=go((n-holes)//7)
    except TimeoutError:
        return None
    if ok: return [[cells[i] for i in pls[r]] for r in res]
    return False
