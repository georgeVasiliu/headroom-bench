import random, itertools
def count(L):
    n=len(L);I=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            pos=[0]*n
            for c,v in enumerate(L[r2]): pos[v]=c
            pi=[pos[L[r1][c]] for c in range(n)]
            I+=sum(1 for c in range(n) if pi[c]>c and pi[pi[c]]==c)
    return I
def build(m, h, f):
    # rows/cols/syms indexed (i,a) i in Zm, a in Z2^2 (h=4) or Z2 (h=2)
    import math
    n=m*h
    def idx(i,a): return i*h+a
    L=[[0]*n for _ in range(n)]
    for i in range(m):
        for a in range(h):
            for j in range(m):
                for b in range(h):
                    L[idx(i,a)][idx(j,b)] = idx((i+j+(f[a][b]))%m, a^b)
    return L
# h=2, m=10, f: Z2xZ2 -> Z10 with parity condition
random.seed(0)
best=0;bestf=None
for t in range(200):
    g=[random.randrange(2) for _ in range(2)]
    f=[[ (random.randrange(5)*2 + g[a^b]) for b in range(2)] for a in range(2)]
    L=build(10,2,f)
    v=count(L)
    if v>best: best=v;bestf=f
print("h=2 m=10 best random twist:",best)
print(bestf)
# h=4, m=5
best2=0
for t in range(200):
    g=[random.randrange(2) for _ in range(4)]
    f=[[ (random.randrange(5)*2 + g[a^b]) for b in range(4)] for a in range(4)]
    L=build(5,4,f)
    v=count(L)
    if v>best2: best2=v
print("h=4 m=5 best random twist:",best2)
