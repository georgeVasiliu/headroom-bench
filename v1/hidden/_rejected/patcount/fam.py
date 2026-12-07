import sys; sys.path.insert(0,'patcount')
from ls import score
import numpy as np
N=18
res=[]
for a in range(1,19):
    p=[(a*i)%19 for i in range(1,19)]; res.append((score(p),a))
print('a*i mod 19:',sorted(res)[-5:])
# Miller-style zigzag / Engen-Vatter-ish: interleave rows going up and down on a sqrt grid
def grid(r,c,tilt=1):
    pts=[]
    for i in range(r):
        for j in range(c):
            pts.append((i*c+ (j if i%2==0 else c-1-j) , j*r + (i if tilt else r-1-i)))
    pts.sort(); ys=sorted(p[1] for p in pts)
    return [ys.index(p[1])+1 for p in pts]
for r,c in ((3,6),(6,3),(2,9),(9,2)):
    for t in (0,1):
        p=grid(r,c,t); print('grid',r,c,t,score(p))
# quadratic residues-ish / powers
for g in (2,3,10,13,14,15):
    p=[pow(g,i,19) for i in range(18)]; print('g^i mod 19',g,score(p))
