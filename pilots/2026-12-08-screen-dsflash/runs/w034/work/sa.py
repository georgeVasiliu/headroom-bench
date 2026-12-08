import numpy as np, random, json, sys
def sc(A):
    A=np.asarray(A,dtype=np.int64)
    return int(np.unique(A[:,None]+A[None,:]).size+np.unique(A[:,None]*A[None,:]).size)
def sc2(A):
    A=np.asarray(A,dtype=np.int64)
    s=int(np.unique(A[:,None]+A[None,:]).size); p=int(np.unique(A[:,None]*A[None,:]).size)
    return s+p,s,p
best=None;bestv=10**9
def init(fam):
    return list(fam)
starts=[[n for n in range(1,321) if (n//(n&-n))<=40],
        [n for n in range(1,449) if (n//(n&-n))<=35],
        [n for n in range(1,513) if (n//(n&-n))<=33]]
random.seed(1)
import time
t0=time.time()
cur=starts[0]; curv=sc(cur)
best=cur[:]; bestv=curv
Mmax=900
T=6.0
iters=0
while time.time()-t0<18:
    iters+=1
    A=cur; i=random.randrange(100); old=A[i]
    r=random.random()
    if r<0.4:
        v=random.randint(1,Mmax)
    elif r<0.6:
        v=max(1,old+random.choice([-3,-2,-1,1,2,3]))
    elif r<0.8:
        v=old*random.choice([2,3,4])//random.choice([1,2,2,3])
        if v<1: v=1
    else:
        v=max(1,old+random.choice([-8,-6,-4,4,6,8,10]))
    if v==old or v in A: continue
    new=A[:]; new[i]=v
    nv=sc(new)
    if nv<=curv or random.random()<pow(2.718,(curv-nv)/T):
        cur=new; curv=nv
        if nv<bestv:
            bestv=nv; best=new[:]
            open('best.txt','w').write('\n'.join(map(str,sorted(best)))+'\n')
            print('improve',nv,sc2(best),max(best),flush=True)
    T=max(0.4,T*0.99995)
print('iters',iters,'best',bestv,sc2(best))
