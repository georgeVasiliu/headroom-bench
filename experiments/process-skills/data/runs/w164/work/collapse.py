import numpy as np, sys
N=650
# build W
W=np.zeros((N+1,N+1),dtype=np.int64)
for d in range(1,N+1):
    L=N//d
    idx=np.arange(1,L+1)*d
    M=np.minimum.outer(np.arange(1,L+1),np.arange(1,L+1))
    W[np.ix_(idx,idx)] += (L-M+1)
fam=sys.argv[1]
# mapping: position i -> (free var, sign)
var=np.zeros(N+1,dtype=int); sg=np.zeros(N+1,dtype=int)
if fam=='A':  # x_i = r_i y_{odd(i)}
    for i in range(1,N+1):
        k=i; t=0
        while k%2==0: k//=2; t+=1
        var[i]=k; sg[i]=1 if t%2==0 else -1
elif fam=='B': # x_{2j-1}=-x_{2j}, free c_j
    for i in range(1,N+1):
        j=(i+1)//2
        var[i]=j; sg[i]=1 if i%2==0 else -1
elif fam=='C': # x_{2j-1}=x_{2j}
    for i in range(1,N+1):
        j=(i+1)//2
        var[i]=j; sg[i]=1
n=var.max()
print(fam,"free vars",n)
# collapse
Wp=np.zeros((n+1,n+1),dtype=np.int64)
for a in range(1,n+1):
    ia=np.where(var==a)[0]
    for b in range(a,n+1):
        ib=np.where(var==b)[0]
        s=np.outer(sg[ia],sg[ib])
        Wp[a,b]+= (W[np.ix_(ia,ib)]*s).sum()
        if a!=b: Wp[b,a]=Wp[a,b]
Wp.tofile('/work/W_%s.bin'%fam)
np.save('/work/var_%s.npy'%fam,var); np.save('/work/sg_%s.npy'%fam,sg)
