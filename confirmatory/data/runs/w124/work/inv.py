from fractions import Fraction as F
import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)

def kernel(m,n):
    N=m*n
    rows=[]
    for s in shapes:
        for a in range(m):
            for b in range(n):
                row=[F(0)]*N
                for x,y in s:
                    row[((x+a)%m)*n+((y+b)%n)]+=1
                rows.append(row)
    # gaussian elimination
    piv=[]; r=0
    for c in range(N):
        p=None
        for i in range(r,len(rows)):
            if rows[i][c]!=0: p=i;break
        if p is None: continue
        rows[r],rows[p]=rows[p],rows[r]
        pv=rows[r][c]
        rows[r]=[v/pv for v in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][c]!=0:
                f=rows[i][c]
                rows[i]=[a-f*b for a,b in zip(rows[i],rows[r])]
        piv.append(c); r+=1
        if r==len(rows): break
    free=[c for c in range(N) if c not in piv]
    return len(free), piv, free, rows

for m in range(1,9):
    for n in range(1,9):
        d,piv,free,rows=kernel(m,n)
        if d>0:
            print(m,n,"kernel dim",d)
