P = [(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)

def solve(p,q,limit=2000000):
    n=p*q
    if n%7: return None,0
    rows=[]
    for sh in S:
        for dx in range(p):
            for dy in range(q):
                m=0; cells=set()
                for (x,y) in sh:
                    c=((x+dx)%p,(y+dy)%q)
                    cells.add(c)
                if len(cells)!=7: continue
                for (x,y) in cells: m|=1<<(x*q+y)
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
        return rec(0), cnt[0]
    except TimeoutError:
        return None, cnt[0]

for p in range(1,16):
    for q in range(p,16):
        if (p*q)%7: continue
        r,c=solve(p,q)
        print(p,q,"TILE" if r else ("timeout" if r is None else "no"),c,flush=True)
