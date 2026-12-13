import sys
N=20
def dihedral():
    # elements (i,j) i in Z10, j in Z2 ; product (i,j)*(k,l) = (i+(-1)^j k mod 10, j^l)
    els=[(i,j) for j in range(2) for i in range(10)]
    idx={e:k for k,e in enumerate(els)}
    L=[]
    for (i,j) in els:
        row=[]
        for (k,l) in els:
            ii=(i + (k if j==0 else -k))%10
            row.append(idx[(ii,j^l)])
        L.append(row)
    return L
def cyclic():
    return [[(r+c)%N for c in range(N)] for r in range(N)]
def write(L,path):
    with open(path,'w') as f:
        for row in L: f.write(' '.join(map(str,row))+'\n')
if __name__=='__main__':
    write(dihedral(),'/work/dihedral.txt')
    write(cyclic(),'/work/cyclic.txt')
