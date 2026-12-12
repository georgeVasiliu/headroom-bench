import sys
def write(path,tab):
    n=len(tab)
    with open(path,'w') as f:
        for r in tab: f.write(' '.join(map(str,r))+'\n')
# dihedral group of order 2m: elements (i,j) i in Zm, j in Z2 ; index = i*2+j
def dihedral(m):
    n=2*m
    def mul(a,b):
        i,j=a; i2,j2=b
        return ((i + (i2 if j==0 else -i2))%m, (j+j2)%2)
    els=[(i,j) for i in range(m) for j in range(2)]
    idx={e:k for k,e in enumerate(els)}
    tab=[[idx[mul(els[r],els[c])] for c in range(n)] for r in range(n)]
    return tab
def cyclic(n):
    return [[(r+c)%n for c in range(n)] for r in range(n)]
def elemab(t):  # Z2^t
    n=1<<t
    return [[r^c for c in range(n)] for r in range(n)]
write('s6.txt',dihedral(3))
write('s8.txt',elemab(3))
write('s10.txt',dihedral(5))
write('s20.txt',dihedral(10))
write('s20z.txt',cyclic(20))
write('s16.txt',elemab(4))
