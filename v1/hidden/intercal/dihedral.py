import sys, os
os.environ['ICN']='20'; sys.path.insert(0,'intercal')
import numpy as np, ls
# D10: elements (k,e): r^k s^e, k in Z10, e in {0,1}; (k1,e1)(k2,e2) = (k1 + (-1)^e1 k2, e1^e2)
def D(m):
    n=2*m; L=np.zeros((n,n),dtype=int)
    for a in range(n):
        for b in range(n):
            k1,e1=a%m,a//m; k2,e2=b%m,b//m
            L[a][b]=((k1+(k2 if e1==0 else -k2))%m)+m*(e1^e2)
    return L
L=D(10); print('D10 intercalates',ls.count(L))
# other groups of order 20: Z2 x D5 (as D10 is isomorphic to Z2 x D5), Dic5, F20 (Frobenius): involution counts 11, 1, 5
open('intercal/d10.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L.tolist())+'\n')
if len(sys.argv)>1:
    b,BL,it=ls.run(L,float(sys.argv[2]),0.15,float(sys.argv[1]),1); print('polished',b)
    open('intercal/d10_polished.txt','w').write('\n'.join(' '.join(map(str,r)) for r in BL.tolist())+'\n')
