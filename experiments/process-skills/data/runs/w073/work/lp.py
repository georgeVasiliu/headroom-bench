import numpy as np
from scipy.optimize import linprog
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
print("num orientations",len(shapes))
placements=[]
for s in shapes:
    w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
    for ox in range(N-w+1):
        for oy in range(N-h+1):
            placements.append([(c[0]+ox,c[1]+oy) for c in s])
print("num placements",len(placements))
for p in [2,3,4,5,6]:
    # variables p*p
    A=np.zeros((len(placements),p*p))
    for i,pl in enumerate(placements):
        for (x,y) in pl:
            A[i,(x%p)*p+(y%p)]+=1
    cnt=np.zeros(p*p)
    for x in range(N):
        for y in range(N):
            cnt[(x%p)*p+(y%p)]+=1
    res=linprog(-cnt,A_ub=-A,b_ub=-np.ones(len(placements)),bounds=[(0,None)]*(p*p),method='highs')
    print("p=",p,"bound",-res.fun)
