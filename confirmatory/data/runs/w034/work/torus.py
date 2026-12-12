import time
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
def solve(W,H,timeout=5):
    N=W*H
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    cands=set()
    for s in sh:
        for oy in range(H):
            for ox in range(W):
                m=0
                for x,y in s: m|=1<<idx[((x+ox)%W,(y+oy)%H)]
                
                if bin(m).count("1")==7: cands.add(m)
    cands=list(cands)
    full=(1<<N)-1
    bycell=[[] for _ in range(N)]
    for i,m in enumerate(cands):
        mm=m
        while mm:
            b=mm&-mm; j=b.bit_length()-1; bycell[j].append(i); mm-=b
    t0=time.time()
    sol=[]
    def rec(covered):
        if time.time()-t0>timeout: raise TimeoutError
        if covered==full: return True
        unc=full^covered
        best=None;bestlist=None
        mm=unc
        while mm:
            b=mm&-mm; j=b.bit_length()-1; mm-=b
            lst=[i for i in bycell[j] if cands[i]&covered==0]
            if not lst: return False
            if best is None or len(lst)<len(bestlist):
                best=j;bestlist=lst
                if len(lst)==1: break
        for i in bestlist:
            sol.append(i)
            if rec(covered|cands[i]): return True
            sol.pop()
        return False
    try: ok=rec(0)
    except TimeoutError: return None
    return [cands[i] for i in sol] if ok else False
for W in range(1,25):
  for H in range(W,25):
    if W*H%7==0 and W*H<=250:
      r=solve(W,H,timeout=3)
      print(W,H,'YES' if r else ('timeout' if r is None else 'no'),flush=True)
      if r: raise SystemExit
