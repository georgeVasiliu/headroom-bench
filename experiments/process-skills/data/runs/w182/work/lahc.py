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
bestref=[10**9,None]
def save():
    open('best.txt','w').write(''.join('+' if v==1 else '-' for v in bestref[1])+'\n')
def lahc(x0, Lh, iters, deadline):
    x=x0[:]; setup(x); E=energy()
    if E<bestref[0]: bestref[0]=E; bestref[1]=x[:]; save()
    hist=[E]*Lh
    i=0
    for it in range(iters):
        if it&1023==0 and time.time()>deadline: return
        p=random.randint(1,N)
        dE=flip(x,p)
        v=hist[i%Lh]
        if E+dE<=v or dE<=0:
            apply(x,p); E+=dE
            if E<bestref[0]: bestref[0]=E; bestref[1]=x[:]; save()
        if E<v: hist[i%Lh]=E
        i+=1
if __name__=='__main__':
    dur=float(sys.argv[1]); Lh=int(sys.argv[2]); seed=int(sys.argv[3])
    random.seed(seed)
    try:
        s=open('best.txt').read().strip(); x0=[1 if c=='+' else -1 for c in s]
        setup(x0); e=energy(); bestref[0]=e; bestref[1]=x0[:]
    except Exception: x0=[random.choice([1,-1]) for _ in range(N)]
    deadline=time.time()+dur
    n=0
    while time.time()<deadline:
        if n%3==0: xx=[random.choice([1,-1]) for _ in range(N)]
        else: xx=[v if random.random()>0.1 else -v for v in bestref[1]]
        lahc(xx, Lh, 5000000, deadline); n+=1
    print('best',bestref[0])
