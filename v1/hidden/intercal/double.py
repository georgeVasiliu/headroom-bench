# decomposition: SA on order 10 (60 s), double it (Z2 x Q10), then SA polish at order 20 (rest of budget)
import sys, os
os.environ['ICN']='10'
sys.path.insert(0,'intercal')
import numpy as np, importlib, ls
L=[[(r+c)%10 for c in range(10)] for r in range(10)]
b,Q,it=ls.run(L,1.5,0.15,float(sys.argv[2]),int(sys.argv[1])); print('order 10 best',b)
D=np.zeros((20,20),dtype=int)
for a in range(2):
    for c in range(2): D[a*10:(a+1)*10,c*10:(c+1)*10]=Q+10*((a+c)%2)
os.environ['ICN']='20'; importlib.reload(ls)
print('doubled',ls.count(D))
open('intercal/double20_raw.txt','w').write('\n'.join(' '.join(map(str,r)) for r in D.tolist())+'\n')
b,BL,it=ls.run(D,0.5,0.15,float(sys.argv[3]),int(sys.argv[1])); print('polished',b)
open('intercal/double20.txt','w').write('\n'.join(' '.join(map(str,r)) for r in BL.tolist())+'\n')
