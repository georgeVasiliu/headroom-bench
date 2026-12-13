P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
cur=list(P); shapes=set()
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
SH=sorted(shapes)
tor=[list(map(int,l.split())) for l in open('sol_14x7_0.txt') if l.strip()]
tor=[frozenset(((l[2*i])%14,(l[2*i+1])%7) for i in range(7)) for l in tor]
lifts=[]
for S in tor:
    found=None
    for s in SH:
        for dx in range(-4,15):
            for dy in range(-4,8):
                cs=tuple(sorted((x+dx,y+dy) for x,y in s))
                if found is None and frozenset(((x)%14,(y)%7) for x,y in cs)==S: found=cs
    lifts.append(found)
def straddle(ox,oy,w,h):
    cnt=0
    for p in lifts:
        for i in range(-1,6):
            for j in range(-1,9):
                cs=[(x+14*i+ox,y+7*j+oy) for x,y in p]
                if not all(0<=x<47 and 0<=y<47 for x,y in cs): continue
                xs=[x for x,y in cs]; ys=[y for x,y in cs]
                if min(xs)<w<=max(xs) or min(ys)<h<=max(ys): cnt+=1
    return cnt
for w,h in [(42,42),(42,35),(35,42),(28,42),(42,28),(28,28),(42,7),(14,42),(28,14),(14,28),(42,14),(14,7),(35,35),(21,42)]:
    res=[]
    for ox in range(14):
        for oy in range(7):
            c=straddle(ox,oy,w,h)
            if c==0: res.append((ox,oy))
    print(w,h,"zero-straddle offsets:",len(res),res[:6])
