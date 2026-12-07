import sys,os
os.environ['PN']='22'; os.environ['PK']='8'
sys.path.insert(0,'patcount'); from ls import *
seed=int(sys.argv[1]); budget=float(sys.argv[2])
p=[(5*i)%23 for i in range(1,23)]; print('seed score',score(p))
b,bp,it=sa(p,budget,seed,T0=float(sys.argv[3]),T1=float(sys.argv[4])); print('seeded',b,'iters',it,bp)
open('patcount/out22_seeded.txt','w').write(' '.join(map(str,bp))+'\n')
