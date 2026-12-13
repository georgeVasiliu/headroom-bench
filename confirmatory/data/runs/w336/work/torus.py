import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def shapes():
    s=set(); cur=P
    for _ in range(4):
        cur=[(b,-a) for a,b in cur]
        s.add(norm(cur)); s.add(norm([(-a,b) for a,b in cur]))
    return [list(x) for x in s]
SH=shapes()
def solve(W,H):
    n=W*H
    if n%7: return None
    placements=set()
    for sh in SH:
        for ox in range(W):
            for oy in range(H):
                m=0
                for a,b in sh:
                    m|=1<<((((oy+b)%H)*W)+((ox+a)%W))
                placements.add(m)
    placements=list(placements)
    bycell=[[] for _ in range(n)]
    for pi,m in enumerate(placements):
        mm=m
        while mm:
            b=mm&-mm;i=b.bit_length()-1;bycell[i].append(pi);mm^=b
    full=(1<<n)-1
    import sys
    sys.setrecursionlimit(10000)
    def rec(covered):
        if covered==full: return []
        rem=full^covered
        best=None;bestl=None
        mm=rem
        while mm:
            b=mm&-mm;i=b.bit_length()-1;mm^=b
            lst=[p for p in bycell[i] if placements[p]&covered==0]
            if not lst: return None
            if bestl is None or len(lst)<len(bestl):
                best=i;bestl=lst
                if len(lst)==1: break
        for p in bestl:
            r=rec(covered|placements[p])
            if r is not None: return [p]+r
        return None
    r=rec(0)
    if r is None: return None
    return [placements[p] for p in r]
if __name__=='__main__':
    W=int(sys.argv[1]);H=int(sys.argv[2])
    r=solve(W,H)
    print('torus',W,H,'OK' if r else 'NO', len(r) if r else 0)
