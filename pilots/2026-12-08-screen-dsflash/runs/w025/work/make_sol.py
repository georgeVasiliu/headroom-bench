import numpy as np, sys
import opt
N=28
z=np.loadtxt('/work/best.txt').ravel()
z=opt.repair(z)
z[2::3]=z[2::3]-1e-9
C=z.reshape(N,3)
with open('/work/solution.txt','w') as f:
    for (x,y,r) in C:
        f.write('%.14f %.14f %.14f\n'%(x,y,r))
print(sum(C[:,2]))
