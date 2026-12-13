import numpy as np, random
N=650
c=np.zeros((N+1,N+1))
for d in range(1,N+1):
    Nd=N//d
    for i in range(1,Nd+1):
        for j in range(1,Nd+1):
            c[i*d][j*d]+= Nd-max(i,j)+1
def Edef(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; tot+=t*t
    return tot
def Equad(x):
    return sum(c[i][j]*x[i]*x[j] for i in range(1,N+1) for j in range(1,N+1))
random.seed(5)
for trial in range(3):
    x=[0]+[random.choice([1,-1]) for _ in range(N)]
    print(Edef(x), Equad(x))
# also alternating
x=[0]+[(1 if i%2 else -1) for i in range(1,N+1)]
print("alt",Edef(x),Equad(x))
