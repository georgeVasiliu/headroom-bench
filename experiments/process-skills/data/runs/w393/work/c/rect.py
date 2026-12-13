import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def shapes():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
S=shapes()
def place(w,h):
    # returns list of (bitmask)
    out=set()
    for sh in S:
        mw=max(a for a,b in sh); mh=max(b for a,b in sh)
        for dx in range(w-mw):
            for dy in range(h-mh):
                m=0
                for a,b in sh:
                    m|=1<<((a+dx)+(b+dy)*w)
                out.add(m)
    return sorted(out)
def tile(w,h,limit=None):
    full=(1<<(w*h))-1
    pl=place(w,h)
    sols=[]
    def rec(cov,sol):
        if cov==full:
            sols.append(list(sol)); return len(sols)>=(limit or 1)
        # first empty
        inv=(~cov)&full
        i=(inv & -inv).bit_length()-1
        for m in pl:
            if m&cov==0 and (m>>i)&1:
                sol.append(m)
                if rec(cov|m,sol): return True
                sol.pop()
        return False
    rec(0,[])
    return sols
if __name__=='__main__':
    for w in range(1,10):
        for h in range(w,16):
            if (w*h)%7: continue
            s=tile(w,h,1)
            print(w,h,len(s), flush=True)
