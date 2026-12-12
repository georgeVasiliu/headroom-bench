exec(open('torus.py').read().split('for W in')[0])
r=solve(7,14,timeout=20)
# For each base piece (set of mod cells), choose lifts to make a contiguous copy of some orientation.
# Find orientation o and translation (ox,oy) such that mod cells match.
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=rots(P)
base=[]
for m in r:
    cells=[(i%7,i//7) for i in range(98) if m>>i&1]
    found=None
    for s in sh:
        w=max(x for x,y in s)+1;h=max(y for x,y in s)+1
        for oy in range(14):
            for ox in range(7):
                img=set(((ox+x)%7,(oy+y)%14) for x,y in s)
                if img==set(cells):
                    found=(s,ox,oy);break
            if found:break
        if found:break
    if not found:
        print('no lift',cells);raise SystemExit
    s,ox,oy=found
    base.append([(ox+x,oy+y) for x,y in s])
# Now repeat base pieces by periods (7,14)
placed=[]
for k in range(-10,11):
  for l in range(-10,11):
    for pc in base:
      placed.append([(x+7*k,y+14*l) for x,y in pc])
# Check 42x42
for W,H in [(42,42),(42,14),(7,42)]:
    cov={}
    cnt=0
    for pc in placed:
        if all(0<=x<W and 0<=y<H for x,y in pc):
            cnt+=1
            for c in pc:
                if c in cov: print('OVERLAP',W,H,c);raise SystemExit
                cov[c]=1
    print(W,H,'pieces',cnt,'covered',len(cov),'of',W*H)
