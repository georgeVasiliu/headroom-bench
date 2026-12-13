import json,time,sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def rots(c):
    out=set(); cur=list(c)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        out.add(norm(cur)); out.add(norm([(-x,y) for x,y in cur]))
    return out
sh=sorted(rots(P))
placed=json.load(open('pattern_best.json'))
cov=set()
for pc in placed: cov.update(map(tuple,pc))
N=47
cells=[(x,y) for y in range(N) for x in range(N) if (x,y) not in cov]
print('remaining',len(cells))
idx={c:i for i,c in enumerate(cells)}
M=len(cells)
cands=[]
for s in sh:
    w=max(x for x,y in s)+1;h=max(y for x,y in s)+1
    for oy in range(N-h+1):
        for ox in range(N-w+1):
            cs=[(x+ox,y+oy) for x,y in s]
            if all(c in idx for c in cs):
                m=0
                for c in cs: m|=1<<idx[c]
                cands.append(m)
cands=list(set(cands))
print('cands',len(cands))
full=(1<<M)-1
bycell=[[] for _ in range(M)]
for i,m in enumerate(cands):
    mm=m
    while mm:
        b=mm&-mm;j=b.bit_length()-1;bycell[j].append(i);mm-=b
t0=time.time()
sol=[]
best=[]
sys.setrecursionlimit(10000)
def rec(covered,holes):
    if time.time()-t0>30: raise TimeoutError
    if covered==full:
        if holes==4: return True
        return False
    unc=full^covered
    # choose cell with fewest options
    bestc=None;bestlist=None
    mm=unc
    while mm:
        b=mm&-mm;j=b.bit_length()-1;mm-=b
        lst=[i for i in bycell[j] if cands[i]&covered==0]
        if bestc is None or len(lst)<len(bestlist):
            bestc=j;bestlist=lst
            if not lst: break
    for i in bestlist:
        sol.append(i)
        if rec(covered|cands[i],holes): return True
        sol.pop()
    if holes<4:
        # hole at bestc
        if rec(covered|(1<<bestc),holes+1): return True
    return False
try:
    ok=rec(0,0)
except TimeoutError:
    print('timeout');ok=False
print('ok',ok,'sol',len(sol))
if ok:
    out=[]
    for i in sol:
        m=cands[i]
        out.append([cells[j] for j in range(M) if m>>j&1])
    json.dump(out,open('fill_extra.json','w'))
    print('saved')
