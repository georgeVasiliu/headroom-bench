import numpy as np
A=np.load('A.npy'); N=650
w,V=np.linalg.eigh(A)
v=V[:,0]
print("eigs",w[:6])
np.set_printoptions(precision=3,suppress=True,linewidth=200)
print("v[0:60]",v[:60])
print("v[60:120]",v[60:120])
print("abs v stats", np.abs(v).min(), np.abs(v).max(), np.sign(v).sum())
x=np.sign(v)
print("E of sign(v):", x@A@x)
# try some simple structured candidates
def Ev(x):
    x=np.asarray(x,float); return x@A@x
cands={}
i=np.arange(1,N+1)
cands['alt']=(-1.0)**i
# multiplicative-ish: (-1)^{floor(i/2)}?
cands['tm']=np.array([1 if bin(k).count('1')%2==0 else -1 for k in i],float)
for name,x in cands.items(): print(name,Ev(x))
