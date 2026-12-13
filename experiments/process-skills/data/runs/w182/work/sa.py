import random, sys, time, math
N=650
divs=[[] for _ in range(N+1)]
for d in range(1,N+1):
    for p in range(d,N+1,d): divs[p].append(d)
Sd=[None]*(N+1); Md=[0]*(N+1)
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
    xp=x[p-1]; tot=0
    for d in divs[p]:
        arr=Sd[d]; i0=p//d-1; M=Md[d]
        T=0
        for m in range(i0,M): T+=arr[m]
        tot += -4*xp*T + 4*(M-i0)
    return tot
def apply(x,p):
    xp=x[p-1]; x[p-1]=-xp; delta=-2*xp
    for d in divs[p]:
        arr=Sd[d]; i0=p//d-1
        for m in range(i0,Md[d]): arr[m]+=delta
def run(x0, iters, T0, T1, bestref, deadline):
    x=x0[:]; setup(x); E=energy()
    if E<bestref[0]:
        bestref[0]=E; bestref[1]=x[:]
    for it in range(iters):
        if it&1023==0 and time.time()>deadline: break
        T=T0*(T1/T0)**(it/iters)
        p=random.randint(1,N)
        dE=flip(x,p)
        if dE<=0 or random.random()<math.exp(-dE/T):
            apply(x,p); E+=dE
            if E<bestref[0]:
                bestref[0]=E; bestref[1]=x[:]
                open('best.txt','w').write(''.join('+' if v==1 else '-' for v in bestref[1])+'\n')
    return E
if __name__=='__main__':
    dur=float(sys.argv[1]); T0=float(sys.argv[2]); T1=float(sys.argv[3]); seed=int(sys.argv[4])
    random.seed(seed)
    bestref=[10**9,None]
    try:
        s=open('best.txt').read().strip(); x0=[1 if c=='+' else -1 for c in s]
        if len(x0)==N:
            setup(x0); bestref[0]=energy(); bestref[1]=x0[:]
    except Exception: pass
    deadline=time.time()+dur
    n=0
    while time.time()<deadline:
        if n%2==0 and bestref[1] is not None:
            x0=[v if random.random()>0.15 else -v for v in bestref[1]]
        else:
            x0=[random.choice([1,-1]) for _ in range(N)]
        run(x0, 3000000, T0, T1, bestref, deadline)
        n+=1
    print('best',bestref[0])
