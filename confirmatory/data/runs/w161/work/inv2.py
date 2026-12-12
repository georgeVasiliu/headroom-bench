import sys
from collections import defaultdict
def shapes_of(P):
    shapes=set(); cur=P
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        for s in (cur,[(-x,y) for x,y in cur]):
            mx=min(c[0] for c in s); my=min(c[1] for c in s)
            shapes.add(tuple(sorted((x-mx,y-my) for x,y in s)))
    return sorted(shapes)
def nullspace(P,period):
    shapes=shapes_of(P); n=period*period
    rows=[]
    for sh in shapes:
        for tx in range(period):
            for ty in range(period):
                r=[0]*n
                for (x,y) in sh: r[((y+ty)%period)*period+((x+tx)%period)]=1
                rows.append(r)
    p=2147483647
    piv=[];r=0
    for c in range(n):
        pr=None
        for i in range(r,len(rows)):
            if rows[i][c]%p: pr=i;break
        if pr is None: continue
        rows[r],rows[pr]=rows[pr],rows[r]
        inv=pow(rows[r][c],p-2,p)
        rows[r]=[(v*inv)%p for v in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][c]%p:
                f=rows[i][c]; rows[i]=[(a-f*b)%p for a,b in zip(rows[i],rows[r])]
        piv.append(c); r+=1
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[0]*n; v[fc]=1
        for i,c in enumerate(piv): v[c]=(-rows[i][fc])%p
        basis.append(v)
    return len(basis),basis
# domino test
print("domino p2", nullspace([(0,0),(0,1)],2)[0])
print("domino p4", nullspace([(0,0),(0,1)],4)[0])
# L tromino tiles rectangles
print("Ltri p4", nullspace([(0,0),(1,0),(0,1)],4)[0])
def tile(P,w,h,limit=3000000):
    shapes=shapes_of(P); N=w*h; full=(1<<N)-1
    pls=set()
    for sh in shapes:
        sw=max(c[0] for c in sh)+1; shh=max(c[1] for c in sh)+1
        if sw>w or shh>h: continue
        for dx in range(w-sw+1):
            for dy in range(h-shh+1):
                m=0
                for (x,y) in sh: m|=1<<((y+dy)*w+(x+dx))
                pls.add(m)
    bylow=defaultdict(list)
    for m in pls:
        low=(m&-m).bit_length()-1; bylow[low].append(m)
    sol=[];nodes=[0]
    sys.setrecursionlimit(100000)
    def dfs(occ):
        nodes[0]+=1
        if nodes[0]>limit: raise TimeoutError
        if occ==full: return True
        inv=~occ&full; low=(inv&-inv).bit_length()-1
        for m in bylow.get(low,[]):
            if m&occ==0:
                sol.append(m)
                if dfs(occ|m): return True
                sol.pop()
        return False
    try: ok=dfs(0)
    except TimeoutError: return 'T'
    return 'Y' if ok else '.'
print("Ltri 2x3", tile([(0,0),(1,0),(0,1)],2,3))
print("domino 2x2", tile([(0,0),(0,1)],2,2))
