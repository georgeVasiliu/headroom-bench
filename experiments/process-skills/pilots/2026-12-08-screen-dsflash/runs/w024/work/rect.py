import sys,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for x,y in cur]))
SH=list(sh)
def placements(W,H):
    pl=[]
    for s in SH:
        bw=max(x for x,y in s)+1; bh=max(y for x,y in s)+1
        for ox in range(W-bw+1):
            for oy in range(H-bh+1):
                pl.append(tuple((x+ox)*H+(y+oy) for x,y in s))
    return pl
def solve(W,H):
    if (W*H)%7: return None
    pl=placements(W,H)
    by=[[i for i,p in enumerate(pl) if c in p] for c in range(W*H)]
    covered=[False]*(W*H); sol=[]
    def rec():
        best=-1; bc=None
        for c in range(W*H):
            if not covered[c]:
                cs=[i for i in by[c] if all(not covered[x] for x in pl[i])]
                if bc is None or len(cs)<len(bc):
                    bc=cs; best=c
                    if not cs: break
        if best<0: return True
        if not bc: return False
        for i in bc:
            p=pl[i]
            for c in p: covered[c]=True
            sol.append(p)
            if rec(): return True
            sol.pop()
            for c in p: covered[c]=False
        return False
    ok=rec(); return sol if ok else None
if __name__=='__main__':
    for (W,H) in [(7,7),(7,14),(4,7),(5,7),(6,7),(7,8),(7,11),(14,14),(21,21),(11,14),(9,7),(7,12),(7,13),(5,14),(10,14)]:
        t=time.time(); s=solve(W,H)
        cells=[]; 
        if s:
            for p in s: cells+=list(p)
        print(W,H,'OK' if s else 'no', len(s) if s else '','cells',len(set(cells)), round(time.time()-t,2)); sys.stdout.flush()
