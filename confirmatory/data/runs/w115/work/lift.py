lines=open('t714.txt').read().split('\n')[1:]
tiles=[]
for ln in lines:
    v=[int(s) for s in ln.split()]
    if len(v)!=14: continue
    tiles.append([(v[2*i],v[2*i+1]) for i in range(7)])
print("tiles",len(tiles))
g=[['.']*7 for _ in range(14)]
for i,t in enumerate(tiles):
    for (x,y) in t: g[y][x]="0123456789abcdef"[i]
for r in g: print(''.join(r))
def best(dx,dy):
    N=47
    placed=[]
    occ=set()
    for i in range(-2,3):
        for j in range(-2,3):
            for t in tiles:
                cells=[(x+7*i+dx, y+14*j+dy) for (x,y) in t]
                if all(0<=x<N and 0<=y<N for x,y in cells):
                    placed.append(cells)
                    for c in cells: occ.add(c)
    return placed,occ
bb=None
for dx in range(7):
    for dy in range(14):
        p,o=best(dx,dy)
        if bb is None or len(o)>bb[0]: bb=(len(o),dx,dy,p,o)
print("best coverage",bb[0],"of 2209 at dx,dy",bb[1],bb[2],"tiles",len(bb[3]))
occ=bb[4]
N=47
rem=[(x,y) for y in range(N) for x in range(N) if (x,y) not in occ]
print("remainder",len(rem))
gr=[['.']*47 for _ in range(47)]
for (x,y) in rem: gr[y][x]='#'
for r in gr: print(''.join(r))
