import sys,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return [list(o) for o in s]
OR=orients()

def tile(W,H,tlim=20.0):
    N=W*H
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    place=[]  # (mask)
    for o in OR:
        for dx in range(W):
            for dy in range(H):
                m=0;ok=True
                for (a,b) in o:
                    x,y=dx+a,dy+b
                    if not(0<=x<W and 0<=y<H): ok=False;break
                    m|=1<<idx[(x,y)]
                if ok: place.append(m)
    place=list(set(place))
    percell=[[] for _ in range(N)]
    for m in place:
        mm=m
        while mm:
            b=mm&-mm; percell[b.bit_length()-1].append(m); mm^=b
    full=(1<<N)-1
    t0=time.time()
    # count solutions up to 1
    sol=[]
    def rec(cov,cnt):
        if time.time()-t0>tlim: raise TimeoutError
        if cov==full:
            sol.append(cnt); return True
        # MRV
        best=-1;bestl=None
        mm=(~cov)&full
        while mm:
            b=mm&-mm; i=b.bit_length()-1; mm^=b
            lst=[m for m in percell[i] if not (m&cov)]
            if bestl is None or len(lst)<len(bestl):
                bestl=lst;best=i
                if not lst: return False
        for m in bestl:
            if rec(cov|m,cnt+1): return True
        return False
    try:
        r=rec(0,0)
    except TimeoutError:
        return None
    return r

for W in range(3,15):
    for H in range(W,15):
        if (W*H)%7: continue
        t=time.time()
        r=tile(W,H,10.0)
        print(W,H,r,round(time.time()-t,2),flush=True)
