import numpy as np
N=650
def E_of(x):
    x=np.asarray(x,dtype=np.int64)
    tot=0
    for d in range(1,N+1):
        s=np.cumsum(x[d-1::d])
        tot+=int((s*s).sum())
    return tot

def thue(n):
    return [(-1)**bin(i).count('1') for i in range(n)]
def alt(n):
    return [(-1)**i for i in range(n)]
def rudinshapiro(n):
    # RS: a_i = (-1)^{number of occurrences of '11' in binary of i}
    out=[]
    for i in range(n):
        b=bin(i)[2:]
        c=sum(1 for j in range(len(b)-1) if b[j:j+2]=='11')
        out.append((-1)**c)
    return out
def paperfold(n):
    # regular paperfolding: t_i = (-1)^{number of 1s in binary of ... }
    # use: v_i in {1,-1} with v_{2i}=v_i, v_{2i+1}=(-1)^i?  Let's use a standard def
    # paperfolding: (-1)^{s_2(3i)}? Actually paperfolding = thue-morse of 3n.
    return [(-1)**bin(3*i).count('1') for i in range(n)]
for name,f in [('alt',alt),('thue',thue),('rs',rudinshapiro),('paper',paperfold)]:
    x=f(N)
    e=E_of(x)
    print(name,e,10**9//e)
