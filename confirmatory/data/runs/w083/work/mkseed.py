import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells);my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set();cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur));SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)
def solve_torus(W,H):
    rows=set();info={}
    for s in SH:
        for ox in range(W):
            for oy in range(H):
                m=0
                for (x,y) in s: m|=1<<(((x+ox)%W)*H+((y+oy)%H))
                if m not in rows: rows.add(m);info[m]=(s,ox,oy)
    rows=list(rows);Nn=W*H;full=(1<<Nn)-1
    rbc=[[] for _ in range(Nn)]
    for m in rows:
        mm=m
        while mm:
            b=mm&-mm;mm^=b
            rbc[b.bit_length()-1].append(m)
    sol=[]
    def rec(cov):
        if cov==full: return True
        unc=full&~cov;best=None;u=unc
        while u:
            b=u&-u;ci=b.bit_length()-1;u^=b
            lst=[m for m in rbc[ci] if not(m&cov)]
            if best is None or len(lst)<len(best):
                best=lst
                if not lst: return False
        for m in best:
            sol.append(m)
            if rec(cov|m): return True
            sol.pop()
        return False
    ok=rec(0)
    return [info[m] for m in sol] if ok else None
W,H=14,7
sol=solve_torus(W,H)
N=47
best=[]
# try many offsets of the periodic tiling
for ax in range(W):
  for ay in range(H):
    pieces=[]
    for (s,ox,oy) in sol:
      for tx in range(-2,6):
        for ty in range(-2,6):
          X=ox+ax+tx*W; Y=oy+ay+ty*H
          cells=[(c[0]+X,c[1]+Y) for c in s]
          if all(0<=c[0]<N and 0<=c[1]<N for c in cells):
            pieces.append(cells)
    # dedupe
    seen=set();res=[]
    for cells in pieces:
      k=tuple(sorted(cells))
      if k in seen: continue
      seen.add(k);res.append(cells)
    if len(res)>len(best): best=res
print("seed pieces",len(best))
with open('seed.txt','w') as f:
    for cells in best:
        f.write(' '.join('%d %d'%c for c in sorted(cells))+'\n')
