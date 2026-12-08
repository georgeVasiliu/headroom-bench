import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for x,y in cur]))
SH=list(sh)
def tile(W,H):
    pls=[]
    for s in SH:
        bw=max(x for x,y in s)+1; bh=max(y for x,y in s)+1
        for ox in range(W-bw+1):
            for oy in range(H-bh+1):
                m=0
                for x,y in s: m|=1<<((x+ox)+(y+oy)*H)
                pls.append(m)
    full=(1<<(W*H))-1
    pls=list(set(pls))
    by=[[] for _ in range(W*H)]
    for m in pls:
        for c in range(W*H):
            if m>>c&1: by[c].append(m)
    sol=[]
    def rec(cov):
        if cov==full: return True
        # first uncovered cell
        c=0
        inv=(~cov)&full
        low=inv & -inv
        c=low.bit_length()-1
        for m in by[c]:
            if m&cov==0:
                sol.append(m)
                if rec(cov|m): return True
                sol.pop()
        return False
    return sol if rec(0) else None
for W,H in [(4,7),(7,7),(5,7),(7,11),(14,14),(7,14)]:
    s=tile(W,H); print(W,H,len(s) if s else None)
