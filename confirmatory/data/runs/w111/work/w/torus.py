import time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
OR=orients()
def tsolve(W,H,tlim=20.0):
    N=W*H
    place=set()
    for o in OR:
        for dx in range(W):
            for dy in range(H):
                m=0
                for (a,b) in o:
                    m|=1<<(((dy+b)%H)*W+((dx+a)%W))
                if bin(m).count('1')==7: place.add(m)
    place=list(place)
    percell=[[] for _ in range(N)]
    for m in place:
        mm=m
        while mm:
            b=mm&-mm; percell[b.bit_length()-1].append(m); mm^=b
    full=(1<<N)-1
    t0=time.time(); sols=[]
    def rec(cov,cur):
        if time.time()-t0>tlim: raise TimeoutError
        if cov==full: sols.append(list(cur)); return True
        mm=(~cov)&full; bestl=None; bi=-1
        while mm:
            b=mm&-mm; i=b.bit_length()-1; mm^=b
            lst=[m for m in percell[i] if not (m&cov)]
            if not lst: return False
            if bestl is None or len(lst)<len(bestl): bestl=lst; bi=i
        for m in bestl:
            cur.append(m)
            if rec(cov|m,cur): return True
            cur.pop()
        return False
    try: r=rec(0,[])
    except TimeoutError: r=None
    return r,sols
for W in range(1,15):
    for H in range(W,15):
        if (W*H)%7 or W*H<7: continue
        r,s=tsolve(W,H,8.0)
        print(W,H,r,flush=True)
        if r: break
