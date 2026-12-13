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
N=47
placed=json.load(open('pattern_valid.json'))
cov=set()
for pc in placed: cov.update(map(tuple,pc))
cells=[(x,y) for y in range(N) for x in range(N) if (x,y) not in cov]
idx={c:i for i,c in enumerate(cells)}; M=len(cells)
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
print('M',M,'cands',len(cands))
# max set packing branch and bound
# order candidates maybe by coverage; simple DFS include/exclude with upper bound
best=[]
t0=time.time()
# exact cover-like search maximizing: choose uncovered cell with fewest options; but holes allowed -> mark cell hole (skip)
sys.setrecursionlimit(10000)
bestcount=[0]; bestsol=[[]]
bycell=[[] for _ in range(M)]
for i,m in enumerate(cands):
    mm=m
    while mm:
        b=mm&-mm;j=b.bit_length()-1;bycell[j].append(i);mm-=b
def rec(covered,chosen):
    if time.time()-t0>20: return
    if len(chosen)+ ( (M - covered.bit_count())//7 ) <= bestcount[0]: return
    # pick uncovered cell with fewest available candidates, if none skip as hole
    unc=((1<<M)-1)^covered
    if unc==0:
        if len(chosen)>bestcount[0]:
            bestcount[0]=len(chosen);bestsol[0]=chosen[:]
            print('new best',bestcount[0],flush=True)
        return
    # choose cell with min options among uncovered
    bestc=None;bestlist=None
    mm=unc
    while mm:
        b=mm&-mm;j=b.bit_length()-1;mm-=b
        lst=[i for i in bycell[j] if cands[i]&covered==0]
        if bestc is None or len(lst)<len(bestlist):
            bestc=j;bestlist=lst
            if not lst: break
    for i in bestlist:
        rec(covered|cands[i],chosen+[i])
    # leave bestc as hole
    rec(covered|(1<<bestc),chosen)
rec(0,[])
print('BEST',bestcount[0])
if bestsol[0]:
    out=[]
    for i in bestsol[0]:
        m=cands[i];out.append([cells[j] for j in range(M) if m>>j&1])
    json.dump(out,open('maxrem_extra.json','w'))
