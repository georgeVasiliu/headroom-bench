import sys, random, itertools
sys.path.insert(0,'/work/c')
from lib import I_of, z, dirprod

def bf(L):
    n=len(L); t=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            for c1 in range(n):
                for c2 in range(c1+1,n):
                    if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: t+=1
    return t

if __name__=='__main__':
    for name,L in [('Z20',z(20)),('V4',dirprod(z(2),z(2))),('V16',dirprod(z(2),z(2),z(2),z(2)))]:
        print(name,I_of(L),bf(L))
    # tensor V2 x Z10
    M=z(2); K=z(10)
    L=[[M[i//10][j//10]*10+K[i%10][j%10] for j in range(20)] for i in range(20)]
    print('V2xZ10 tensor', I_of(L), bf(L))
