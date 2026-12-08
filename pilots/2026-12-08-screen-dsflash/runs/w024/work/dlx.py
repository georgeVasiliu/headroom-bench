import sys, time, random
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for x,y in cur]))
SH=list(sh)
prim={}; sec={}
for y in range(N):
    for x in range(N):
        if x%2==0 and y%2==0: prim[(x,y)]=len(prim)
        else: sec[(x,y)]=len(sec)
NP=len(prim); NS=len(sec); NC=NP+NS
rows=[]
for s in SH:
    bw=max(x for x,y in s)+1; bh=max(y for x,y in s)+1
    for ox in range(N-bw+1):
        for oy in range(N-bh+1):
            cells=[(x+ox,y+oy) for x,y in s]
            pi=[prim[c] for c in cells if c in prim]
            assert len(pi)==3
            si=[NP+sec[c] for c in cells if c in sec]
            rows.append((pi,si))
sys.stderr.write('rows %d NP %d NS %d\n'%(len(rows),NP,NS))
L=[];R=[];U=[];D=[];C=[];SZ=[];NR=[]
def newnode():
    L.append(0);R.append(0);U.append(0);D.append(0);C.append(0);SZ.append(0);NR.append(-1); return len(L)-1
root=newnode()
hdrs=[0]*(NC+1); hdrs[0]=root
prev=root
for c in range(1,NC+1):
    h=newnode(); hdrs[c]=h; C[h]=c
    U[h]=h; D[h]=h
    R[prev]=h; L[h]=prev; prev=h
R[prev]=root; L[root]=prev
for ri,(pi,si) in enumerate(rows):
    first=-1
    for c1 in pi+si:
        h=hdrs[c1+1]
        n=newnode(); C[n]=c1+1; NR[n]=ri
        un=U[h]; U[n]=un; D[n]=h; D[un]=n; U[h]=n; SZ[h]+=1
        if first<0:
            first=n; R[n]=n; L[n]=n
        else:
            pl=L[first]; R[pl]=n; L[n]=pl; R[n]=first; L[first]=n
def cover(c):
    h=hdrs[c]
    R[L[h]]=R[h]; L[R[h]]=L[h]
    i=D[h]
    while i!=h:
        j=R[i]
        while j!=i:
            U[D[j]]=U[j]; D[U[j]]=D[j]; SZ[C[j]]-=1
            j=R[j]
        i=D[i]
def uncover(c):
    h=hdrs[c]
    i=U[h]
    while i!=h:
        j=L[i]
        while j!=i:
            SZ[C[j]]+=1; U[D[j]]=j; D[U[j]]=j
            j=L[j]
        i=U[i]
    R[L[h]]=h; L[R[h]]=h
soln=[]
def search():
    if R[root]==root: return True
    # choose min primary column
    best=-1; bs=10**9
    j=R[root]
    while j!=root:
        c=C[j]
        if c<=NP and SZ[j]<bs:
            bs=SZ[j]; best=j
            if bs<=1: break
        j=R[j]
    if bs==10**9: return False  # only secondary left -> done (shouldn't happen since primary count)
    if bs==0: return False
    h=best; c=C[h]
    cover(c)
    i=D[h]
    while i!=h:
        soln.append(NR[i])
        j=R[i]
        while j!=i:
            cover(C[j]); j=R[j]
        if search(): return True
        j=L[i]
        while j!=i:
            uncover(C[j]); j=L[j]
        soln.pop()
        i=D[i]
    uncover(c)
    return False
t=time.time()
ok=search()
sys.stderr.write('time %f ok %s len %d\n'%(time.time()-t,ok,len(soln)))
if ok:
    with open('sol_192.txt','w') as f:
        for ri in soln:
            pi,si=rows[ri]
            cells=sorted([ (x,y) for (x,y),v in prim.items() if False])
    # regenerate cells: store? recompute from row index
    cells=[]
    # rebuild mapping rowid->cells
    rl=[]
    for s in SH:
        bw=max(x for x,y in s)+1; bh=max(y for x,y in s)+1
        for ox in range(N-bw+1):
            for oy in range(N-bh+1):
                rl.append([(x+ox,y+oy) for x,y in s])
    out=[]
    for ri in soln:
        with open('sol_192.txt','a') as f:
            f.write(' '.join('%d %d'%(c[0],c[1]) for c in rl[ri])+'\n')
    print('SCORE',len(soln))
