import numpy as np, random, sys, time
N=650
A=np.load('A.npy')
def E_of(x): return int(x@A@x)
def descend(x,g,deadline):
    # steepest descent
    while True:
        d=-4*x*g
        p=int(np.argmin(d))
        if d[p]>=0: return x,g
        xp=x[p]
        x[p]=-xp
        g-=2*xp*A[:,p]
        if time.time()>deadline: return x,g
def run(x0, deadline, log=None):
    x=np.array(x0,dtype=np.int64)
    g=A@x
    x,g=descend(x,g,deadline)
    best=x.copy(); bg=g.copy(); bE=int(x@g)
    cur=x.copy(); cg=g.copy()
    t=0
    while time.time()<deadline:
        t+=1
        x=cur.copy(); g=cg.copy()
        k=random.choice([2,2,3,4,6])
        for p in random.sample(range(N),k):
            xp=x[p]; x[p]=-xp; g-=2*xp*A[:,p]
        x,g=descend(x,g,deadline)
        e=int(x@g)
        if e<bg:
            bg=e; best=x.copy()
            if log: print(t,e,flush=True)
        if e<=int(cur@cg): cur=x.copy(); cg=g.copy()
    return best,bg,t
random.seed(1)
thue=np.array([1 if bin(i).count('1')%2==0 else -1 for i in range(N)],dtype=np.int64)
print('start',E_of(thue))
dl=time.time()+25
best,bg,t=run(thue,dl,log=True)
print('best',bg,'iters',t)
np.save('best_x.npy',best)
s=''.join('+' if v>0 else '-' for v in best)
open('sol_ls.txt','w').write(s)
