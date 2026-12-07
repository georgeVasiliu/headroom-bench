# order 33 from Lempel-Golomb Costas arrays over GF(32) (order 30) + 3 insertions (beam)
import sys, time
import numpy as np
sys.path.insert(0,'dvec'); from ls import score
import constr_lib as cl
def mul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1
        if a&32: a^=0b100101
        b>>=1
    return r
def powers(g):
    out=[1]
    for _ in range(30): out.append(mul(out[-1],g))
    return out          # g^0..g^30
prim=[g for g in range(2,32) if len(set(powers(g)))==31]
arrs=set()
for a in prim:
    pa=powers(a)
    for b in prim:
        pb=powers(b); logb={pb[j]:j for j in range(31)}
        perm=[logb[1^pa[i]] for i in range(1,31)]     # a^i + b^j = 1
        assert sorted(perm)==list(range(1,31))
        arrs.add(tuple(perm))
arrs=[list(a) for a in arrs]; print(len(arrs),'Golomb arrays; all Costas:',all(cl.scores(np.array([a]))[0]==435 for a in arrs))
b=cl.beam(arrs,cl.all_insertions,3,int(sys.argv[1])); print('golomb insert:',b[0])
assert score(b[1])==b[0]
open('dvec/golomb_ext.txt','w').write(' '.join(map(str,b[1]))+'\n')
