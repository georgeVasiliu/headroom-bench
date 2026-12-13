from fractions import Fraction
import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for x,y in cur]))
SH=sorted(sh)

def nullspace(a,b):
    n=a*b
    rows=[]
    for S in SH:
        for tx in range(a):
            for ty in range(b):
                r=[0]*n
                for dx,dy in S:
                    r[((ty+dy)%b)*a+((tx+dx)%a)]+=1
                rows.append(r)
    # gaussian elimination
    mat=[[Fraction(x) for x in r] for r in rows]
    piv=[]; row=0
    for col in range(n):
        sel=None
        for i in range(row,len(mat)):
            if mat[i][col]!=0: sel=i;break
        if sel is None: continue
        mat[row],mat[sel]=mat[sel],mat[row]
        pv=mat[row][col]
        mat[row]=[x/pv for x in mat[row]]
        for i in range(len(mat)):
            if i!=row and mat[i][col]!=0:
                f=mat[i][col]
                mat[i]=[x-f*y for x,y in zip(mat[i],mat[row])]
        piv.append(col); row+=1
        if row==len(mat): break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[Fraction(0)]*n
        v[fc]=1
        for i,pc in enumerate(piv):
            v[pc]=-mat[i][fc]
        basis.append(v)
    return basis

for (a,b) in [(2,2),(3,3),(4,4),(5,5),(6,6),(7,7),(4,7),(7,4),(2,7),(7,2),(3,7),(7,3),(5,7),(7,5),(6,7),(7,6),(8,8),(2,3),(3,4),(4,6),(6,4),(8,7),(7,8)]:
    bs=nullspace(a,b)
    print(a,b,'dim',len(bs))
    for v in bs[:3]:
        print('   ', [str(x) for x in v])
