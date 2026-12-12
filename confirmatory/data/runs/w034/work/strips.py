import time,sys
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
def solve_region(cells, holes_allowed=0, timeout=30, verbose=False):
    cells=list(cells); idx={c:i for i,c in enumerate(cells)}; M=len(cells)
    cands=[]
    for s in sh:
        w=max(x for x,y in s)+1;h=max(y for x,y in s)+1
        minx=min(x for x,y in cells);maxx=max(x for x,y in cells)
        miny=min(y for x,y in cells);maxy=max(y for x,y in cells)
        for oy in range(miny,maxy-h+2):
            for ox in range(minx,maxx-w+2):
                cs=[(x+ox,y+oy) for x,y in s]
                if all(c in idx for c in cs):
                    m=0
                    for c in cs: m|=1<<idx[c]
                    cands.append(m)
    cands=list(set(cands))
    if verbose: print('M',M,'cands',len(cands))
    full=(1<<M)-1
    bycell=[[] for _ in range(M)]
    for i,m in enumerate(cands):
        mm=m
        while mm:
            b=mm&-mm;j=b.bit_length()-1;bycell[j].append(i);mm-=b
    t0=time.time();sol=[]
    sys.setrecursionlimit(10000)
    def rec(covered,holes):
        if time.time()-t0>timeout: raise TimeoutError
        if covered==full:
            return holes==holes_allowed
        unc=full^covered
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
        if holes<holes_allowed:
            if rec(covered|(1<<bestc),holes+1): return True
        return False
    try: ok=rec(0,0)
    except TimeoutError: return None,None
    if not ok: return False,None
    out=[]
    for i in sol:
        m=cands[i];out.append([cells[j] for j in range(M) if m>>j&1])
    return True,out

# bottom strip 42x5 at x0..41 y42..46
bot=[(x,y) for y in range(42,47) for x in range(42)]
r=solve_region(bot,0,timeout=30,verbose=True)
print('bottom',r[0])
# right strip x42..46 y0..46
right=[(x,y) for y in range(47) for x in range(42,47)]
r2=solve_region(right,4,timeout=30,verbose=True)
print('right',r2[0])
import json
if r[0]: json.dump(r[1],open('bot.json','w'))
if r2[0]: json.dump(r2[1],open('right.json','w'))
