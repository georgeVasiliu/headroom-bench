# sqpack: valley-filling decoder (lowest valley gets first fitting square in priority order, against taller wall) + SA over order
import sys, random, time, math
import os
N=int(os.environ.get("SQN","45")); SM=int(os.environ.get("SQM","22"))
def decode(order):
    h=[0]*N; used=[False]*(SM+1); out=[]; area=0
    while True:
        m=min(h)
        if m>=N: break
        x0=h.index(m); x1=x0
        while x1<N and h[x1]==m: x1+=1
        w=x1-x0; room=N-m
        lw=h[x0-1] if x0>0 else N; rw=h[x1] if x1<N else N
        lim=min(w,room); pick=0
        for s in order:
            if not used[s] and s<=lim: pick=s; break
        if pick==0:
            wall=min(lw,rw)
            for i in range(x0,x1): h[i]=wall
            continue
        xa=x0 if lw>=rw else x1-pick
        used[pick]=True; out.append((xa,m,pick)); area+=pick*pick
        for i in range(xa,xa+pick): h[i]=m+pick
    return area,out
def sa(order,budget,seed,T0=30.0,T1=2.0):
    rnd=random.Random(seed); order=list(order); cur,_=decode(order); best=cur; bo=order[:]
    t0=time.process_time(); it=0
    while True:
        el=time.process_time()-t0
        if el>budget: break
        T=T0*(T1/T0)**(el/budget); it+=1
        i,j=rnd.sample(range(SM),2)
        if rnd.random()<0.5: order[i],order[j]=order[j],order[i]; u=0
        else: x=order.pop(i); order.insert(j,x); u=1
        s,_=decode(order)
        if s>=cur or rnd.random()<math.exp((s-cur)/T):
            cur=s
            if cur>best: best=cur; bo=order[:]
        else:
            if u==0: order[i],order[j]=order[j],order[i]
            else: x=order.pop(j); order.insert(i,x)
    return best,bo,it
if __name__=='__main__':
    seed=int(sys.argv[1]); budget=float(sys.argv[2])
    b,bo,it=sa(list(range(SM,0,-1)),budget,seed); print('sa2',seed,'best',b,'iters',it,bo)
    a,out=decode(bo); open(f'sqpack/out_sa2_{seed}.txt','w').write('\n'.join('%d %d %d'%t for t in out)+'\n')
