import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orient():
    cur=list(P); out=set()
    for _ in range(4):
        for mir in (0,1):
            q=[((-x if mir else x),y) for (x,y) in cur]
            mx=min(a for a,b in q); my=min(b for a,b in q)
            out.add(tuple(sorted(((a-mx,b-my) for a,b in q))))
        cur=[(y,-x) for (x,y) in cur]
    return sorted(out)
OR=orient()
def torus(p,q):
    n=p*q
    if n%7: return None
    full=(1<<n)-1
    pls=set()
    for s in OR:
        for dy in range(q):
            for dx in range(p):
                m=0
                for (x,y) in s: m|=1<<(((y+dy)%q)*p+((x+dx)%p))
                pls.add(m)
    pls=list(pls)
    bycell=[[] for _ in range(n)]
    for i,m in enumerate(pls):
        mm=m
        while mm:
            b=(mm&-mm).bit_length()-1; mm&=mm-1
            bycell[b].append(i)
    sol=[]
    cnt=[0]
    def rec(used):
        if used==full: return True
        cnt[0]+=1
        if cnt[0]>2000000: return None
        rem=full&~used
        best=None;bo=None
        mm=rem
        while mm:
            b=(mm&-mm).bit_length()-1; mm&=mm-1
            opts=[i for i in bycell[b] if pls[i]&used==0]
            if best is None or len(opts)<len(best):
                best=opts;bo=b
                if len(opts)==0: break
        if not best: return False
        for i in best:
            sol.append(i)
            r=rec(used|pls[i])
            if r: return True
            if r is None: return None
            sol.pop()
        return False
    r=rec(0)
    return r,sol,pls,cnt[0]
for (p,q) in [(7,2),(7,3),(7,4),(7,5),(7,6),(7,7),(7,8),(7,9),(14,2),(14,3),(14,4),(4,7),(3,7),(2,7),(5,7),(6,7),(8,7),(9,7),(8,14)]:
    r=torus(p,q)
    print(p,q,"->",("TILED" if r[0] else ("NO" if r[0] is False else "TIMEOUT")),"nodes",r[3] if r else None)
    if r[0]:
        print("  placements:", [bin(m) for m in [r[2][i] for i in r[1]]][:4])
        break
