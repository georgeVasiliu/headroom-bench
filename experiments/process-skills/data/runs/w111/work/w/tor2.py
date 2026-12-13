import time,sys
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
def tsolve(W,H):
    N=W*H
    place=set()
    for o in OR:
        for dx in range(W):
            for dy in range(H):
                m=0
                for (a,b) in o: m|=1<<(((dy+b)%H)*W+((dx+a)%W))
                if bin(m).count('1')==7: place.add(m)
    place=list(place)
    percell=[[] for _ in range(N)]
    for m in place:
        mm=m
        while mm:
            b=mm&-mm; percell[b.bit_length()-1].append(m); mm^=b
    full=(1<<N)-1
    sols=[]
    def rec(cov,cur):
        if cov==full: sols.append(list(cur)); return True
        mm=(~cov)&full; bestl=None
        while mm:
            b=mm&-mm; i=b.bit_length()-1; mm^=b
            lst=[m for m in percell[i] if not (m&cov)]
            if not lst: return False
            if bestl is None or len(lst)<len(bestl): bestl=lst
        for m in bestl:
            cur.append(m)
            if rec(cov|m,cur): return True
            cur.pop()
        return False
    r=rec(0,[])
    out=[]
    for m in sols[0]:
        cs=[(i%W,i//W) for i in range(N) if m>>i&1]
        out.append(cs)
    return out
sol=tsolve(7,14)
print("7x14 pieces:",len(sol))
for cs in sol: print(cs)
N=47
best=None
for a in range(7):
    for b in range(14):
        cells=set(); cnt=0
        for i in range(-2,10):
            for j in range(-2,6):
                for cs in sol:
                    pc=[(a+i*7+x, b+j*14+y) for (x,y) in cs]
                    if all(0<=u<N and 0<=v<N for u,v in pc) and not any(c in cells for c in pc):
                        for c in pc: cells.add(c)
                        cnt+=1
        if best is None or cnt>best[0]: best=(cnt,a,b)
print("best offset",best,"free",N*N-7*best[0])
