import sys,time
def solve(P,W,H,tlim=10.0):
    def norm(c):
        mx=min(a for a,b in c); my=min(b for a,b in c)
        return tuple(sorted((a-mx,b-my) for a,b in c))
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    OR=sorted(s)
    N=W*H
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    place=set()
    for o in OR:
        for dx in range(W):
            for dy in range(H):
                m=0;ok=True
                for (a,b) in o:
                    x,y=dx+a,dy+b
                    if not(0<=x<W and 0<=y<H): ok=False;break
                    m|=1<<idx[(x,y)]
                if ok: place.add(m)
    place=list(place)
    percell=[[] for _ in range(N)]
    for m in place:
        mm=m
        while mm:
            b=mm&-mm; percell[b.bit_length()-1].append(m); mm^=b
    full=(1<<N)-1
    t0=time.time(); cnt=[0]
    def rec(cov):
        cnt[0]+=1
        if time.time()-t0>tlim: raise TimeoutError
        if cov==full: return True
        mm=(~cov)&full; bestl=None
        while mm:
            b=mm&-mm; i=b.bit_length()-1; mm^=b
            lst=[m for m in percell[i] if not (m&cov)]
            if not lst: return False
            if bestl is None or len(lst)<len(bestl): bestl=lst
        for m in bestl:
            if rec(cov|m): return True
        return False
    try: r=rec(0)
    except TimeoutError: r=None
    return r,cnt[0]
print("2x2 square 4x4:",solve([(0,0),(0,1),(1,0),(1,1)],4,4))
print("bar 7 7x3:",solve([(i,0) for i in range(7)],7,3))
print("L tromino 3x2:",solve([(0,0),(0,1),(1,0)],3,2))
