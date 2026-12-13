import random,sys
N=650
def build():
    A=[[0]*(N+1) for _ in range(N+1)]
    for d in range(1,N+1):
        L=N//d
        for k in range(1,L+1):
            i=k*d
            for l in range(k,L+1):
                w=L-l+1
                j=l*d
                A[i][j]+=w
                if i!=j: A[j][i]+=w
    return A
A=build()
def energy(x):
    return sum(x[i]*x[j]*A[i][j] for i in range(1,N+1) for j in range(1,N+1))
def descend(x, maxit=100000):
    y=[0]*(N+1)
    for i in range(1,N+1):
        y[i]=sum(A[i][j]*x[j] for j in range(1,N+1))
    E=sum(x[i]*y[i] for i in range(1,N+1))
    improved=True
    while improved:
        improved=False
        best=None;bd=0
        for i in range(1,N+1):
            d=-4*x[i]*(y[i]-A[i][i]*x[i])
            if d<bd: bd=d;best=i
        if best is not None:
            i=best
            E+=bd
            xi=x[i]
            x[i]=-xi
            for j in range(1,N+1):
                y[j]-=2*xi*A[j][i]
            improved=True
    return E,x
if __name__=='__main__':
    random.seed(int(sys.argv[1]))
    best=10**9
    for t in range(20):
        x=[0]+[random.choice([1,-1]) for _ in range(N)]
        e,x=descend(x)
        if e<best: best=e; print(t,e,flush=True)
    print('best',best)
