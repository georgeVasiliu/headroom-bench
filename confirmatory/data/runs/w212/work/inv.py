import cmath, math
from fractions import Fraction
cells=[(0,0),(2,0),(0,1),(1,1),(2,1),(0,2),(0,3)]
# all 8 orientations
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
S=set(); cur=list(cells)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
print(len(S),"orientations")
# find roots of unity alpha (order m), beta (order n) with sum over piece = 0
found=[]
MAXO=24
for m in range(1,MAXO+1):
    for a in range(m):
        al=cmath.exp(2j*math.pi*a/m)
        for n in range(1,MAXO+1):
            for b in range(n):
                be=cmath.exp(2j*math.pi*b/n)
                if a==0 and b==0: continue
                for sh in S:
                    s=sum(al**x*be**y for x,y in sh)
                    if abs(s)<1e-9:
                        found.append((m,a,n,b,sh))
                        break
print("found",len(found))
def boardsum(m,a,n,b,orient,W=47,H=47):
    al=cmath.exp(2j*math.pi*a/m); be=cmath.exp(2j*math.pi*b/n)
    sx=sum(al**x for x in range(W)); sy=sum(be**y for y in range(H))
    return sx*sy
seen=set()
for (m,a,n,b,sh) in found:
    key=(m,a%m,n,b%n)
    if key in seen: continue
    seen.add(key)
    v=boardsum(m,a,n,b,sh)
    print("period",m,n,"a,b",a,b,"boardsum",complex(v).real.__round__(6),complex(v).imag.__round__(6),"|v|",abs(v).__round__(6))
