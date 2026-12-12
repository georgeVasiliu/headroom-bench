import random
N=650
def direct(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; E+=t*t
    return E
# build A
A=[[0]*(N+1) for _ in range(N+1)]
for d in range(1,N+1):
    M=N//d
    for a in range(1,M+1):
        ia=d*a
        for b in range(1,M+1):
            A[ia][d*b]+= M-max(a,b)+1
def quad(x):
    s=0
    for i in range(1,N+1):
        for j in range(1,N+1):
            s+=A[i][j]*x[i-1]*x[j-1]
    return s
s=open('solution.txt').read().strip()
x=[1 if c=='+' else -1 for c in s if c in '+-']
print(len(x), direct(x), quad(x))
random.seed(1)
x=[random.choice([-1,1]) for _ in range(N)]
print("random", direct(x), quad(x))
