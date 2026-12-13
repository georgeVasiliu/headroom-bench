import numpy as np, math
N=650
# W matrix
W=np.zeros((N+1,N+1),dtype=np.int64)
for d in range(1,N+1):
    L=N//d
    for i in range(d,N+1,d):
        for j in range(d,N+1,d):
            W[i,j]+= L - max(i,j)//d + 1
np.save('W.npy',W)
x=np.ones(N+1,dtype=np.int64); x[0]=0
E=int(x@W@x)
print("all-ones E",E)
# check vs verify direct
def Edir(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
print("dir",Edir(x))
