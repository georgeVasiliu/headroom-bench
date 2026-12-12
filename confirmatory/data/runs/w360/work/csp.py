import random, sys, time
NX,NY,NZ=7,8,9
def runs(mask):
    r=[];z=0
    # find runs on cycle 9
    seen=[(mask>>i)&1 for i in range(9)]
    start=None
    for i in range(9):
        if seen[i] and not seen[(i-1)%9]: start=i
    if start is None:
        if all(seen): return [list(range(9))]
        return []
    cur=[];i=start
    while True:
        if seen[i]: cur.append(i)
        else:
            if cur: r.append(cur); cur=[]
        i=(i+1)%9
        if i==start: break
    if cur: r.append(cur)
    return r
cands=[]
for mask in range(512):
    if bin(mask).count('1')!=5: continue
    R=runs(mask)
    if len(R)!=2: continue
    ends=set()
    for rr in R:
        ends.add(rr[0]); ends.add(rr[-1])
    cands.append((mask,ends))
print("cands",len(cands),file=sys.stderr)
C=len(cands)
comp=[[False]*C for _ in range(C)]
for i in range(C):
    for j in range(C):
        inter=cands[i][0]&cands[j][0]
        if bin(inter).count('1')==1:
            b=inter.bit_length()-1
            if b in cands[i][1] and b in cands[j][1]:
                comp[i][j]=True
def shared(i,j):
    return (cands[i][0]&cands[j][0]).bit_length()-1
# cells
cells=[(x,y) for x in range(NX) for y in range(NY)]
idx={c:k for k,c in enumerate(cells)}
nbrs=[]
for (x,y) in cells:
    l=[]
    for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
        l.append(idx[((x+dx)%NX,(y+dy)%NY)])
    nbrs.append(l)
NC=len(cells)
def cost(a):
    c=0
    for k in range(NC):
        for j in nbrs[k]:
            if not comp[a[k]][a[j]]: c+=1
    return c//2
best=None
t0=time.time()
while time.time()-t0<12:
    a=[random.randrange(C) for _ in range(NC)]
    cur=cost(a)
    it=0
    while cur>0 and it<20000:
        it+=1
        # pick conflicted cell
        bad=[k for k in range(NC) if any(not comp[a[k]][a[j]] for j in nbrs[k])]
        if not bad: break
        k=random.choice(bad)
        bestv=None;bestl=[]
        for v in range(C):
            s=sum(1 for j in nbrs[k] if not comp[v][a[j]])
            if bestv is None or s<bestv: bestv=s;bestl=[v]
            elif s==bestv: bestl.append(v)
        a[k]=random.choice(bestl)
        cur=cost(a)
    if cur==0:
        print("FOUND cost0")
        # check distinct shared values per cell
        ok=True
        for k in range(NC):
            vals=[shared(a[k],a[j]) for j in nbrs[k]]
            if len(set(vals))!=4: ok=False;break
        print("distinct ok",ok)
        if ok:
            open('csp_sol.txt','w').write(repr(a))
            print("SAVED")
            break
    else:
        pass
