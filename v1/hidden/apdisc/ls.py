# apdisc: x in {+-1}^n, E = sum over d>=1, m>=1, m*d<=n of (x_d + x_2d + ... + x_md)^2
import sys, random, time, math
import numpy as np
n=int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1].isdigit() else 650
def energy(x):           # x: array length n+1, x[0] unused
    E=0
    for d in range(1,n+1):
        s=np.cumsum(x[d::d]); E+=int((s*s).sum())
    return E
def sa_flip(x,budget,seed,T0,T1):
    rnd=random.Random(seed); x=np.array(x,dtype=np.int64)
    S=[None]+[np.cumsum(x[d::d]) for d in range(1,n+1)]
    DIV=[[d for d in range(1,i+1) if i%d==0] for i in range(n+1)]
    E=sum(int((s*s).sum()) for s in S[1:]); best=E; bx=x.copy(); t0=time.process_time(); it=0; T=T0
    while True:
        if it%200==0:
            el=time.process_time()-t0
            if el>budget: break
            T=T0*(T1/T0)**(el/budget)
        it+=1
        i=rnd.randint(1,n); c=-2*int(x[i]); dE=0
        for d in DIV[i]:
            seg=S[d][i//d-1:]
            dE+=2*c*int(seg.sum())+c*c*len(seg)
        if dE<=0 or rnd.random()<math.exp(-dE/T):
            for d in DIV[i]: S[d][i//d-1:]+=c
            x[i]=-x[i]; E+=dE
            if E<best: best=E; bx=x.copy()
    assert energy(bx)==best
    return best,bx,it
PR=[p for p in range(2,n+1) if all(p%q for q in range(2,int(p**.5)+1))]
SPF=[0]*(n+1)
for p in PR:
    for m in range(p,n+1,p):
        if SPF[m]==0: SPF[m]=p
def mult(signs):        # completely multiplicative from signs at primes (dict p->+-1)
    x=np.ones(n+1,dtype=np.int64)
    for m in range(2,n+1): x[m]=signs[SPF[m]]*x[m//SPF[m]]
    return x
def sa_mult(budget,seed,T0,T1,init=None):
    rnd=random.Random(seed)
    sg=init or {p:rnd.choice((1,-1)) for p in PR}
    x=mult(sg); E=energy(x); best=E; bs=dict(sg); t0=time.process_time(); it=0
    while True:
        el=time.process_time()-t0
        if el>budget: break
        T=T0*(T1/T0)**(el/budget); it+=1
        p=rnd.choice(PR); sg[p]=-sg[p]; E2=energy(mult(sg))
        if E2<=E or rnd.random()<math.exp((E-E2)/T):
            E=E2
            if E<best: best=E; bs=dict(sg)
        else: sg[p]=-sg[p]
    return best,mult(bs),it
def dump(x,fn): open(fn,'w').write(''.join('+' if v>0 else '-' for v in x[1:])+'\n')
if __name__=='__main__':
    mode=sys.argv[2]; seed=int(sys.argv[3]); budget=float(sys.argv[4])
    LB=sum(1 for d in range(1,n+1) for m in range(1,n//d+1) if m%2)
    print('n',n,'terms',sum(n//d for d in range(1,n+1)),'LB',LB)
    if mode=='flip':
        x=np.array([0]+[random.Random(seed).choice((1,-1)) for _ in range(n)]); print('random E',energy(x))
        b,bx,it=sa_flip(x,budget,seed,30.0,1.0)
    elif mode=='mult':
        b,bx,it=sa_mult(budget,seed,30.0,1.0)
    elif mode=='chi3':
        # x_m = chi_3(m with factors of 3 removed): completely multiplicative with x_3=+1
        sg={p:(1 if p%3==1 else -1) for p in PR}; sg[3]=1
        x=mult(sg); print('chi3-type E',energy(x))
        sg[3]=-1; print('chi3-type (x3=-1) E',energy(mult(sg)))
        b,bx,it=sa_mult(budget,seed,5.0,0.5,init=sg)
    elif mode=='hybrid':
        h=float(sys.argv[5])
        b,bx,it=sa_mult(budget*h,seed,30.0,1.0); print('mult stage',b)
        b,bx,it=sa_flip(bx,budget*(1-h),seed,3.0,0.5)
    print(mode,seed,'E',b,'score',10**9//b,'iters',it); dump(bx,f'apdisc/out_{mode}_{seed}.txt')
    if mode=='chi3' and len(sys.argv)>5:
        b2,bx2,it=sa_flip(bx,float(sys.argv[5]),seed,float(sys.argv[6]),0.3); print('flip polish from',b,'->',b2); dump(bx2,'apdisc/out_chi3_polish.txt')
