import sys
P = [(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)

def solve(m,n,limit=200000):
    # cells idx = x*n+y
    rows=[]  # (mask, list of cells)
    for sh in S:
        w=max(x for x,y in sh)+1; h=max(y for x,y in sh)+1
        for dx in range(m-w+1):
            for dy in range(n-h+1):
                mask=0
                for (x,y) in sh: mask|=1<<((x+dx)*n+y+dy)
                rows.append(mask)
    # index by cell
    bycell=[[] for _ in range(m*n)]
    for i,r in enumerate(rows):
        mm=r
        while mm:
            b=mm&-mm; j=b.bit_length()-1; bycell[j].append(i); mm^=b
    full=(1<<(m*n))-1
    cnt=0
    def rec(covered, sol):
        nonlocal cnt
        cnt+=1
        if cnt>limit: raise TimeoutError
        if covered==full: return True
        # pick uncovered cell with fewest options
        best=-1; bestopts=None
        free = ~covered & full
        mm=free
        while mm:
            b=mm&-mm; j=b.bit_length()-1; mm^=b
            opts=[i for i in bycell[j] if rows[i]&covered==0]
            if not opts: return False
            if bestopts is None or len(opts)<len(bestopts):
                best=j; bestopts=opts
                if len(opts)==1: break
        for i in bestopts:
            sol.append(i)
            if rec(covered|rows[i],sol): return True
            sol.pop()
        return False
    try:
        ok=rec(0,[])
    except TimeoutError:
        return None
    return ok

for m in range(1,20):
    for n in range(m,20):
        if m*n%7: continue
        r=solve(m,n)
        if r is None: print(m,n,"TIMEOUT",flush=True)
        elif r: print(m,n,"TILEABLE",flush=True)
        else: print(m,n,"no",flush=True)
