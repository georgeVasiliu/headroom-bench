P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
O=orients()
def tsolve(W,H):
    N=W*H; pls=set()
    for o in O:
        for dx in range(W):
            for dy in range(H):
                cells=tuple(sorted(((x+dx)%W)*H+((y+dy)%H) for x,y in o))
                if len(set(cells))==7: pls.add(cells)
    pl=[list(p) for p in pls]
    bycell=[[] for _ in range(N)]
    for i,p in enumerate(pl):
        for c in p: bycell[c].append(i)
    used=[False]*N
    res=[]
    def rec(rem,cur):
        if not rem: res.extend(cur); return True
        best=None;bl=None
        for c in rem:
            l=[i for i in bycell[c] if not any(used[x] for x in pl[i])]
            if bl is None or len(l)<bl:
                bl=len(l);best=c
                if bl==0: return False
        for i in bycell[best]:
            p=pl[i]
            if any(used[x] for x in p): continue
            for x in p: used[x]=True
            cur.append(p)
            if rec([c for c in rem if c not in p],cur): return True
            cur.pop()
            for x in p: used[x]=False
        return False
    rec(list(range(N)),[]); return res
s=tsolve(14,7)
g=[['.']*14 for _ in range(7)]
import string
for k,p in enumerate(s):
    ch=string.ascii_uppercase[k%26]
    for c in p:
        x,y=divmod(c,7); g[y][x]=ch
for row in g: print(''.join(row))
print()
for p in s:
    print([(c//7,c%7) for c in p])
