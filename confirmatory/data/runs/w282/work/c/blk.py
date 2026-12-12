import random, itertools, sys
sys.path.insert(0,'/work/c')
from lib import I_of, z, dirprod

def block(M, Ks):
    # M: m x m Latin, Ks: dict (i,j)-> k x k Latin (on symbols 0..k-1)
    m=len(M); k=len(Ks[(0,0)])
    n=m*k
    L=[[0]*n for _ in range(n)]
    for i in range(m):
        for x in range(k):
            for j in range(m):
                for y in range(k):
                    g=M[i][j]; zz=Ks[(i,j)][x][y]
                    L[i*k+x][j*k+y]=g*k+zz
    return L

def randlat(n,rng):
    # simple randomized backtracking Latin square
    L=[[-1]*n for _ in range(n)]
    def bt(pos):
        if pos==n*n: return True
        r,c=divmod(pos,n)
        vals=list(range(n)); rng.shuffle(vals)
        for v in vals:
            if v in L[r] or any(L[rr][c]==v for rr in range(r)):
                continue
            L[r][c]=v
            if bt(pos+1): return True
            L[r][c]=-1
        return False
    bt(0); return L

if __name__=='__main__':
    rng=random.Random(1)
    V4=dirprod(z(2),z(2)); Z5=z(5)
    # m=4,k=5, M=V4
    Ks={(i,j):Z5 for i in range(4) for j in range(4)}
    print('m4k5 V4 blocks Z5:', I_of(block(V4,Ks)))
    # random order5 squares
    best=0
    for t in range(20):
        Ks={(i,j):randlat(5,rng) for i in range(4) for j in range(4)}
        v=I_of(block(V4,Ks)); best=max(best,v)
    print('m4k5 random:',best)
    # m=5,k=4, M=Z5, blocks V4
    Ks={(i,j):V4 for i in range(5) for j in range(5)}
    print('m5k4 Z5 blocks V4:', I_of(block(Z5,Ks)))
    best=0
    for t in range(20):
        Ks={(i,j):randlat(4,rng) for i in range(5) for j in range(5)}
        v=I_of(block(Z5,Ks)); best=max(best,v)
    print('m5k4 random:',best)
    # m=2,k=10
    V2=z(2)
    for Kname,K in [('Z10',z(10)),('Z2xZ5',dirprod(z(2),z(5)))]:
        Ks={(i,j):K for i in range(2) for j in range(2)}
        print('m2k10',Kname, I_of(block(V2,Ks)))
    # m=10,k=2
    for Mname,M in [('Z10',z(10)),('Z2xZ5',dirprod(z(2),z(5)))]:
        Ks={(i,j):z(2) for i in range(10) for j in range(10)}
        print('m10k2',Mname, I_of(block(M,Ks)))
