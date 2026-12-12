import numpy as np
from scipy.optimize import linprog
base=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(base)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
for p in [7,14,21]:
    n=p*p
    A=[]
    for s in shapes:
        for tx in range(p):
            for ty in range(p):
                row=[0.0]*n
                for (x,y) in s:
                    row[((y+ty)%p)*p+((x+tx)%p)]+=1.0
                A.append(row)
    c=-np.ones(n)
    res=linprog(c,A_ub=np.array(A),b_ub=np.ones(len(A)),bounds=[(0,None)]*n,method='highs')
    print("p=%d LP max density*7 = %.6f  -> density %.6f  (pieces on 47x47 approx %.2f)"%(p,-res.fun/n, -res.fun/n/7*7/7, -res.fun/n*2209/7))
    w=res.x.reshape(p,p)
    print("  weight matrix (rounded):")
    print(np.round(w,3))
