P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
pat=[]
for ln in open('pat.txt'):
    v=[int(t) for t in ln.split()]
    pat.append([(v[2*i],v[2*i+1]) for i in range(7)])
print("npat",len(pat))
# check torus coverage
cov={}
ok=True
for q,cells in enumerate(pat):
    for c in cells:
        if c in cov: print("TORUS OVERLAP",c); ok=False
        cov[c]=q
print("torus cells",len(cov),"of",14*7,"ok",ok)
# lift
lift=[]
for q,cells in enumerate(pat):
    S=set(cells); f=None
    for s in shapes:
        for ox in range(14):
            for oy in range(7):
                T=set(((ox+x)%14,(oy+y)%7) for x,y in s)
                if T==S: f=(s,ox,oy); break
            if f: break
        if f: break
    if not f: print("LIFT FAIL",q); break
    lift.append(f)
print("lifted",len(lift))
best=(-1,None)
for a in range(14):
    for b in range(7):
        cnt=0; cells={}
        for (s,ox,oy) in lift:
            for i in range(-4,5):
                for j in range(-3,4):
                    X0=a+14*i; Y0=b+7*j
                    cc=[(X0+ox+x,Y0+oy+y) for x,y in s]
                    if all(0<=x<47 and 0<=y<47 for x,y in cc):
                        cnt+=1
                        for c in cc:
                            if c in cells: print("OVERLAP",c)
                            cells[c]=1
        if cnt>best[0]: best=(cnt,(a,b),len(cells))
print("best clip",best)

print("=== grid of tiling over 0..41 x 0..20 with offset(6,6)")
lab={}
q=0
for (s,ox,oy) in lift:
    for i in range(-4,5):
        for j in range(-3,4):
            X0=6+14*i; Y0=6+7*j
            cc=[(X0+ox+x,Y0+oy+y) for x,y in s]
            for c in cc: lab[c]=q
    q+=1
for y in range(21):
    print("".join("%X"%lab.get((x,y),9) if (x,y) in lab else "." for x in range(42)))
print("=== pieces intersecting board / inside, over big window density")
inside=0; inter=0
for (s,ox,oy) in lift:
    for i in range(-6,8):
        for j in range(-4,8):
            X0=6+14*i; Y0=6+7*j
            cc=[(X0+ox+x,Y0+oy+y) for x,y in s]
            ins=all(0<=x<47 and 0<=y<47 for x,y in cc)
            it=any(0<=x<47 and 0<=y<47 for x,y in cc)
            inside+=ins; inter+=it
print("inside",inside,"intersect",inter)
