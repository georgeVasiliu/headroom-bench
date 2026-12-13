import itertools, random
def count(L,n):
    c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            # rel perm: map a[c]->b[c]
            p=[0]*n
            for c in range(n): p[a[c]]=b[c]
            for x in range(n):
                if p[x]>x and p[p[x]]==x: c+=1
    return c
# dihedral of order 20: elements (i,s) i in Z10, s in Z2 ; mult: (i,s)*(j,t)=(i+(-1)^s j, s+t)
n=20
idx={}
for i in range(10):
    for s in range(2):
        idx[(i,s)]=len(idx)
def mul(x,y):
    i,s=x; j,t=y
    return ((i+ (j if s==0 else -j))%10, (s+t)%2)
els=[None]*n
for k,v in idx.items(): els[v]=k
L=[[idx[mul(els[r],els[c])] for c in range(n)] for r in range(n)]
print("D20", count(L,n))
# Z2^2 x Z5
def L2():
    els=[(a,b) for a in range(2) for b in range(2) for c in range(5)]
    # actually Z2xZ2xZ5
    pass
els=[(a,b,c) for a in range(2) for b in range(2) for c in range(5)]
idx={e:i for i,e in enumerate(els)}
L=[[idx[((els[r][0]+els[c][0])%2,(els[r][1]+els[c][1])%2,(els[r][2]+els[c][2])%5)] for c in range(n)] for r in range(n)]
print("Z2^2xZ5", count(L,n))
