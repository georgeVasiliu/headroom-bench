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

def solve(cells, limit=10**7):
    cells=set(cells)
    n=len(cells)
    if n%7: return False,"size"
    idx={c:i for i,c in enumerate(sorted(cells))}
    rows=[]
    for sh in S:
        for dx in range(-3,60):
            for dy in range(-3,60):
                pl=[(x+dx,y+dy) for x,y in sh]
                if all(p in cells for p in pl):
                    m=0
                    for p in pl: m|=1<<idx[p]
                    rows.append(m)
    rows=list(set(rows))
    bycell=[[] for _ in range(n)]
    for i,r in enumerate(rows):
        mm=r
        while mm:
            b=mm&-mm; j=b.bit_length()-1; bycell[j].append(i); mm^=b
    full=(1<<n)-1
    cnt=[0]
    def rec(cov):
        cnt[0]+=1
        if cnt[0]>limit: raise TimeoutError
        if cov==full: return True
        free=~cov&full
        # pick free cell with fewest opts
        bestopts=None
        mm=free
        while mm:
            b=mm&-mm; j=b.bit_length()-1; mm^=b
            opts=[i for i in bycell[j] if rows[i]&cov==0]
            if not opts: return False
            if bestopts is None or len(opts)<len(bestopts):
                bestopts=opts
                if len(opts)==1: break
        for i in bestopts:
            if rec(cov|rows[i]): return True
        return False
    try:
        return rec(0),"nodes=%d"%cnt[0]
    except TimeoutError:
        return None,"timeout"

# sanity: two pieces
r=solve([(x,y) for x,y in P]+[(x,y+4) for x,y in P])
print("sanity2",r)
