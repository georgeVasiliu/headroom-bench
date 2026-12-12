import numpy as np
N=650
DIVS=[[] for _ in range(N+1)]
for d in range(1,N+1):
    for j in range(d,N+1,d): DIVS[j].append(d)
C=np.array([sum((N//d)-j//d+1 for d in DIVS[j]) for j in range(1,N+1)],dtype=np.int64)
class State:
    def __init__(self,x):
        self.x=np.array(x,dtype=np.int64)
        self.S=[None]*(N+1)
        E=0
        for d in range(1,N+1):
            y=self.x[d-1::d]
            s=np.cumsum(y)
            self.S[d]=s
            E+=int((s.astype(np.int64)**2).sum())
        self.E=E
    def flips(self,j):
        xj=self.x[j-1]
        for d in DIVS[j]:
            k=j//d-1
            arr=self.S[d]
            old=arr[k:]
            new=old-2*xj
            self.E+=int((new*new).sum()-(old*old).sum())
            arr[k:]=new
        self.x[j-1]=-xj
    def deltas(self):
        T=np.zeros(N,dtype=np.int64)
        for d in range(1,N+1):
            arr=self.S[d]
            ss=np.cumsum(arr[::-1])[::-1]
            T[d-1::d]+=ss
        return 4*C-4*self.x*T
    def recompute(self):
        E=0
        for d in range(1,N+1):
            y=self.x[d-1::d]; s=np.cumsum(y); self.S[d]=s; E+=int((s*s).sum())
        self.E=E
