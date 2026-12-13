import numpy as np
N=650
A=np.load('A.npy')
def E(x): return int(x@(A@x))
def per_d(x):
    xx=np.concatenate(([0],x)); out=[]
    for d in range(1,N+1):
        p=np.cumsum(xx[d::d]); out.append(int((p*p).sum()))
    return out
# Thue-Morse
tm=np.array([1 if bin(i).count('1')%2==0 else -1 for i in range(N)])
print("thuemorse",E(tm), per_d(tm)[:8])
# Rudin-Shapiro
def rs(n):
    a,b=1,1; out=[]
    # standard: r(n) via bit pairs
    res=[]
    for i in range(n):
        # count occurrences of '11' in binary
        s=bin(i)[2:]
        c=sum(1 for j in range(len(s)-1) if s[j:j+2]=='11')
        res.append(-1 if c%2 else 1)
    return np.array(res)
r=rs(N)
print("rudinshapiro",E(r), per_d(r)[:8])
# paperfolding-ish / period4 block (+,+,-,-)
p4=np.array([1 if (i//2)%2==0 else -1 for i in range(N)])
print("block2",E(p4), per_d(p4)[:8])
# sign of thue morse 3-automatic: parity of ternary digit sum
def t3(n): return np.array([1 if sum(map(int,bin(0)[2:]))==0 and sum(int(c) for c in np.base_repr(i,3))%2==0 else -1 for i in range(n)])
x3=np.array([1 if sum(int(c) for c in np.base_repr(i,3))%2==0 else -1 for i in range(N)])
print("ternary",E(x3), per_d(x3)[:8])
