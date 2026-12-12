import itertools
N=10
def el(i,j): return i*2+j
def mul(a,b):
    i,j=divmod(a,2); k,l=divmod(b,2)
    return el((i + (k if j==0 else -k))%N, (j+l)%2)
L=[[mul(a,b) for b in range(20)] for a in range(20)]
with open('sol_dihedral.txt','w') as f:
    for r in L: f.write(' '.join(map(str,r))+'\n')
