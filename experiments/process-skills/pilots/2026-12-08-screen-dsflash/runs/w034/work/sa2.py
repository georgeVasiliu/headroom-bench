import numpy as np, random, time
def sc(A):
    A=np.asarray(A,dtype=np.int64)
    return int(np.unique(A[:,None]+A[None,:]).size+np.unique(A[:,None]*A[None,:]).size)
def sc2(A):
    A=np.asarray(A,dtype=np.int64)
    return int(np.unique(A[:,None]+A[None,:]).size),int(np.unique(A[:,None]*A[None,:]).size)
def build(L,primes,cap):
    A=[]
    for m in range(1,min(L,cap)+1):
        if any(m%q==0 for q in primes): continue
        stack=[m]
        while stack:
            v=stack.pop()
            A.append(v)
            for q in primes:
                if v*q<=cap: stack.append(v*q)
    return sorted(set(A))
start=[int(x) for x in open("best.txt")]
random.seed(99)
cur=list(start); curv=sc(cur); best=cur[:]; bestv=curv
open('best.txt','w').write('\n'.join(map(str,sorted(best)))+'\n')
t0=time.time(); T=2.5; it=0; Mm=420
smooth=set(build(30,(2,3,5,7,11),1000))
while time.time()-t0<2.6:
    it+=1
    i=random.randrange(100); old=cur[i]
    r=random.random()
    if r<0.35: v=random.randint(1,Mm)
    elif r<0.55:
        v=max(1,old+random.choice([-4,-3,-2,-1,1,2,3,4,6,8]))
    elif r<0.8:
        c=random.choice(sorted(smooth)); v=c
        if v in cur: continue
    else:
        v=max(1,min(Mm,old*random.choice([2,3,4,6])//random.choice([2,3,4])))
    if v==old or v in cur: continue
    cur[i]=v; nv=sc(cur)
    if nv<=curv or random.random()<2.718**((curv-nv)/T):
        curv=nv
        if nv<bestv:
            bestv=nv; best=cur[:]; open('best.txt','w').write('\n'.join(map(str,sorted(best)))+'\n')
            print('imp',nv,sc2(best),flush=True)
    else:
        cur[i]=old
    T=max(0.35,T*0.99993)
print('it',it,'best',bestv,sc2(best))
