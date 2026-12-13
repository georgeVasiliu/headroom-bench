P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def rots(c):
    out=set(); cur=list(c)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        out.add(norm(cur)); out.add(norm([(-x,y) for x,y in cur]))
    return sorted(out)
S=rots(P)
F=[[(0,0),(1,0),(1,1),(0,2),(1,2),(2,2),(3,2)],
   [(0,1),(4,1),(5,1),(6,1),(6,2),(0,3),(6,3)],
   [(2,0),(2,1),(3,1),(0,13),(1,13),(2,13),(3,13)],
   [(3,0),(4,0),(5,0),(6,0),(3,12),(4,12),(4,13)],
   [(4,2),(5,2),(5,3),(0,4),(4,4),(5,4),(6,4)],
   [(1,3),(2,3),(3,3),(4,3),(3,4),(3,5),(4,5)],
   [(1,4),(2,4),(2,5),(1,6),(2,6),(3,6),(4,6)],
   [(0,5),(1,5),(5,5),(6,5),(0,6),(0,7),(1,7)],
   [(5,6),(6,6),(6,7),(0,8),(1,8),(5,8),(6,8)],
   [(2,7),(3,7),(4,7),(5,7),(4,8),(4,9),(5,9)],
   [(2,8),(3,8),(3,9),(2,10),(3,10),(4,10),(5,10)],
   [(3,11),(4,11),(5,11),(6,11),(5,12),(5,13),(6,13)],
   [(0,9),(1,9),(2,9),(6,9),(1,10),(1,11),(2,11)],
   [(0,10),(6,10),(0,11),(0,12),(1,12),(2,12),(6,12)]]
out=[]
for f in F:
    fs=set((x%7,y%14) for x,y in f)
    found=None
    for si,s in enumerate(S):
        for dx in range(-8,15):
            for dy in range(-16,30):
                cs=set(((x+dx)%7,(y+dy)%14) for x,y in s)
                if cs==fs:
                    found=(si,dx,dy); break
            if found: break
        if found: break
    out.append(found)
    print(found, sorted(( (x+found[1], y+found[2]) for x,y in S[found[0]])))
# verify all 14 pieces are disjoint as plane sets mod 7,14 and cover everything
allcells=set()
for (si,dx,dy) in out:
    for x,y in S[si]:
        c=((x+dx)%7,(y+dy)%14)
        assert c not in allcells, c
        allcells.add(c)
print("covered",len(allcells))
print(out)
