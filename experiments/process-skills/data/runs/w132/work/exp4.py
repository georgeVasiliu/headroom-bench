import numpy as np
A=np.load('A.npy').astype(np.float64)
ev,evec=np.linalg.eigh(A)
np.set_printoptions(precision=3,suppress=True,linewidth=250)
v=evec[:,0]
print("ev0 first 40:",v[:40])
print("ev0 idx 40..80:",v[40:80])
print("ev0 signs:",np.sign(v[:80]))
print("ev1 signs:",np.sign(evec[:80,1]))
print("ev2 signs:",np.sign(evec[:80,2]))
bg=np.load('bestgreedy.npy')
print("best greedy x first 80:",bg[:80].astype(int))
print("corr with ev0", np.dot(bg,v)/np.linalg.norm(bg)/np.linalg.norm(v))
# per-d breakdown for best greedy
xx=np.concatenate(([0],bg))
tot=[]
for d in range(1,30):
    p=np.cumsum(xx[d::d]); tot.append((d,int((p*p).sum())))
print(tot)
