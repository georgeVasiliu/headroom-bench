import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
shapes=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    for s in (cur,[(-x,y) for x,y in cur]):
        mx=min(c[0] for c in s); my=min(c[1] for c in s)
        shapes.add(tuple(sorted((x-mx,y-my) for x,y in s)))
shapes=sorted(shapes)
def strip(H,W):
    full=(1<<H)-1
    place_at=[[] for _ in range(W)]
    for sh in shapes:
        sw=max(c[0] for c in sh)+1; shh=max(c[1] for c in sh)+1
        if shh>H: continue
        for dx in range(W-sw+1):
            for dy in range(H-shh+1):
                m=[0,0,0,0]
                for (x,y) in sh: m[x]|=1<<(y+dy)
                place_at[dx].append((m[0],m[1],m[2],m[3]))
    sys.setrecursionlimit(10000)
    memo={}
    def f(c,a,b,d):
        if c==W: return 0 if (a|b|d)==0 else -10**6
        key=(c,a,b,d)
        if key in memo: return memo[key]
        free=full^a
        best=-10**6
        # enumerate coverings of column c
        def rec(rem,b2,d2,e,cnt):
            nonlocal best
            if rem==0:
                v=cnt+f(c+1,b2,d2,e)
                if v>best: best=v
                return
            low=rem&-rem
            for (m0,m1,m2,m3) in place_at[c]:
                if (m0&low) and (m0&rem)==m0 and not(m1&b2) and not(m2&d2) and not(m3&e):
                    rec(rem^m0,b2|m1,d2|m2,e|m3,cnt+1)
            rec(rem^low,b2,d2,e,cnt)
        rec(free,b,d,0,0)
        memo[key]=best
        return best
    r=f(0,0,0,0)
    return r,len(memo)
for H in [2,3,4,5,6,7,8]:
    print(H, strip(H,47))

print("H10W10",strip(10,10))
print("H10W9",strip(9,10))
print("H5W10",strip(5,10))
