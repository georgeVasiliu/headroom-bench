# H = F_2^5, points A = 16 points (H/<e4>), B = 4 points (H/K), K=<e1,e2,e3>
# h=(du1,du2,du3,du4,dt)
def perm(h):
    du1,du2,du3,du4,dt = h
    p = [0]*20
    for a in range(16):          # A-point coords (a1,a2,a3,a4)
        a1,a2,a3,a4 = (a>>0)&1,(a>>1)&1,(a>>2)&1,(a>>3)&1
        b1,b2,b3,b4 = a1^du1,a2^du2,a3^du3,a4^dt
        p[a] = b1|(b2<<1)|(b3<<2)|(b4<<3)
    for b in range(4):           # B-point coords (c1,c2)
        c1,c2 = (b>>0)&1,(b>>1)&1
        p[16+b] = 16 + ((c1^du4) | ((c2^dt)<<1))
    return p

def fpf(h):
    du1,du2,du3,du4,dt = h
    fixesA = (du1==0 and du2==0 and du3==0 and dt==0)
    fixesB = (du4==0 and dt==0)
    return not (fixesA or fixesB)

cands=[]
for m in range(32):
    h = tuple((m>>i)&1 for i in range(5))
    if fpf(h): cands.append(h)
print("num fpf non-identity:", len(cands))
rows=[list(range(20))]+[perm(h) for h in cands[:19]]
# validate
assert all(sorted(r)==list(range(20)) for r in rows)
for c in range(20):
    assert len(set(rows[r][c] for r in range(20)))==20
cnt=0
for r1 in range(20):
    for r2 in range(r1+1,20):
        a,b=rows[r1],rows[r2]
        # sigma maps symbol -> symbol
        s=[0]*20
        for c in range(20): s[a[c]]=b[c]
        # count 2-cycles
        seen=[False]*20
        for x in range(20):
            if not seen[x]:
                y=s[x]; seen[x]=True
                if y!=x:
                    seen[y]=True
                    if s[y]==x: cnt+=1
print("intercalates:",cnt)
open('solution.txt','w').write("\n".join(" ".join(map(str,r)) for r in rows)+"\n")
