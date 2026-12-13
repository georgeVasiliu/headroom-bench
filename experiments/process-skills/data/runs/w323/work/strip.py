import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        for refl in (False,True):
            q=[(-x,y) for x,y in cur] if refl else cur[:]
            mx=min(c[0] for c in q); my=min(c[1] for c in q)
            s.add(tuple(sorted((x-mx,y-my) for x,y in q)))
    return sorted(s)
OR=orients()
def shapes(H):
    sh=set()
    for o in OR:
        minx=min(c[0] for c in o)
        for (ax,ay) in o:
            if ax!=minx: continue
            offs=tuple(sorted((x-ax,y-ay) for x,y in o))
            sh.add(offs)
    return sorted(sh)
def solve(W,H,HOLES):
    SH=shapes(H)
    NEG=-10**9
    import sys
    sys.setrecursionlimit(10000)
    memo={}
    def f(x,m0,m1,m2,h):
        if x>=W:
            return 0 if (m0|m1|m2)==0 else NEG
        key=(x,m0,m1,m2,h)
        if key in memo: return memo[key]
        memo[key]=NEG
        r=fill(x,m0,m1,m2,0,h)
        memo[key]=r
        return r
    def fill(x,m0,m1,m2,m3,h):
        # lowest empty row in m0
        y=-1
        for i in range(H):
            if not (m0>>i)&1: y=i; break
        if y<0:
            return f(x+1,m1,m2,m3,h)
        key=(x,m0,m1,m2,m3,h,1)
        if key in memo: return memo[key]
        memo[key]=NEG
        best=NEG
        if h>0:
            best=max(best,fill(x,m0|(1<<y),m1,m2,m3,h-1))
        for offs in SH:
            ok=True
            nm=[m0,m1,m2,m3]
            for (dx,dy) in offs:
                yy=y+dy
                if yy<0 or yy>=H: ok=False;break
                if x+dx>=W: ok=False;break
                if dx==0 and dy<0: ok=False;break
                if (nm[dx]>>yy)&1: ok=False;break
                nm[dx]|=1<<yy
            if not ok: continue
            v=fill(x,nm[0],nm[1],nm[2],nm[3],h)
            if v>NEG:
                best=max(best,v+1)
        memo[key]=best
        return best
    res=f(0,0,0,0,HOLES)
    return res,len(memo)
if __name__=='__main__':
    W=int(sys.argv[1]);H=int(sys.argv[2]);HO=int(sys.argv[3])
    r,n=solve(W,H,HO)
    print(W,H,HO,'maxpieces',r,'cells',W*H,'memo',n)
