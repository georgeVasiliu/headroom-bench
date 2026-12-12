import itertools
N=20
# dihedral group D20: elements r^i (i in Z10) and r^i s. index: i for rotations, 10+i for reflections
def mul(a,b):
    # a=(i,0/1) meaning r^i or r^i s
    ia,sa=a; ib,sb=b
    if sa==0 and sb==0: return ((ia+ib)%10,0)
    if sa==0 and sb==1: return ((ia+ib)%10,1)
    if sa==1 and sb==0: return ((ia-ib)%10,1)
    if sa==1 and sb==1: return ((ia-ib)%10,0)
def idx(e):
    i,s=e
    return i if s==0 else 10+i
def elem(k):
    return (k%10, 0) if k<10 else (k-10,1)
L=[[idx(mul(elem(r),elem(c))) for c in range(N)] for r in range(N)]
open('d20.txt','w').write('\n'.join(' '.join(map(str,row)) for row in L)+'\n')
