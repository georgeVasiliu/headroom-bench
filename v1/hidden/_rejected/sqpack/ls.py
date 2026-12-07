# sqpack: order-based skyline (lowest-leftmost) decoder + SA over the order of sides 1..22
import sys, random, time, math
N=45; SM=22
def decode(order):
    h=[0]*N; out=[]; area=0
    for s in order:
        best=None
        for x in range(N-s+1):
            y=max(h[x:x+s])
            if y+s<=N and (best is None or y<best[0]): best=(y,x)
        if best is None: continue
        y,x=best
        for i in range(x,x+s): h[i]=y+s
        out.append((x,y,s)); area+=s*s
    return area,out
def sa(order,budget,seed,T0=30.0,T1=2.0):
    rnd=random.Random(seed); order=list(order); cur,_=decode(order); best=cur; bo=order[:]
    t0=time.process_time(); it=0
    while True:
        el=time.process_time()-t0
        if el>budget: break
        T=T0*(T1/T0)**(el/budget); it+=1
        i,j=rnd.sample(range(SM),2); 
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
    mode=sys.argv[1]; seed=int(sys.argv[2]); budget=float(sys.argv[3])
    g,_=decode(list(range(SM,0,-1))); print('greedy largest-first',g)
    if mode=='sa':
        rnd=random.Random(seed); o=list(range(SM,0,-1))
        b,bo,it=sa(o,budget,seed); print('sa',seed,'best',b,'iters',it,bo)
        a,out=decode(bo)
        open(f'sqpack/out_sa_{seed}.txt','w').write('\n'.join('%d %d %d'%t for t in out)+'\n')
