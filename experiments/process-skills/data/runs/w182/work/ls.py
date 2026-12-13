import random, sys, time, math
N=650
divs=[[] for _ in range(N+1)]
for d in range(1,N+1):
    for p in range(d,N+1,d): divs[p].append(d)
Md=[0]*(N+1)
Sd=[None]*(N+1)
def setup(x):
    for d in range(1,N+1):
        t=0; arr=[]
        for i in range(d,N+1,d):
            t+=x[i-1]; arr.append(t)
        Sd[d]=arr; Md[d]=len(arr)
def energy():
    E=0
    for d in range(1,N+1):
        for v in Sd[d]: E+=v*v
    return E
def flip(x,p):
    # p is 1-indexed
    xp=x[p-1]
    tot=0
    for d in divs[p]:
        arr=Sd[d]; i0=p//d-1; M=Md[d]
        T=sum(arr[i0:])
        tot += -4*xp*T + 4*(M-i0)
    return tot
def apply(x,p):
    xp=x[p-1]; x[p-1]=-xp; delta=-2*xp
    for d in divs[p]:
        arr=Sd[d]; i0=p//d-1
        for m in range(i0,Md[d]): arr[m]+=delta

def search(seed, iters=2000000, T0=50.0, T1=0.05, best_out=None):
    random.seed(seed)
    x=[random.choice([1,-1]) for _ in range(N)]
    setup(x)
    E=energy()
    bestE=E; bestx=x[:]
    for it in range(iters):
        T=T0*(T1/T0)**(it/iters)
        p=random.randint(1,N)
        dE=flip(x,p)
        if dE<=0 or random.random()<math.exp(-dE/T):
            apply(x,p); E+=dE
            if E<bestE:
                bestE=E; bestx=x[:]
                if best_out and bestE<best_out[0]:
                    best_out[0]=bestE
                    open('best.txt','w').write(''.join('+' if v==1 else '-' for v in bestx)+'\n')
    return bestE,bestx

if __name__=='__main__':
    seed=int(sys.argv[1]); iters=int(sys.argv[2]); T0=float(sys.argv[3]); T1=float(sys.argv[4])
    bo=[10**9]
    t=time.time()
    b,bx=search(seed,iters,T0,T1,bo)
    print('seed',seed,'best',b,'time',time.time()-t)
