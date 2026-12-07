# SA: replace one element; cost = |A+A|+|A*A| with multiset counters (incremental)
import sys, random, time, math
import os
N=int(os.environ.get("SPN","44"))
def cost(A):
    A=list(A); s=set(); p=set()
    for i in range(N):
        for j in range(i,N): s.add(A[i]+A[j]); p.add(A[i]*A[j])
    return len(s)+len(p)
def sa(A,M,budget,seed,T0=3.0,T1=0.2,cands=None):
    rnd=random.Random(seed); A=list(A)
    from collections import Counter
    cs=Counter(); cp=Counter()
    for i in range(N):
        for j in range(i,N): cs[A[i]+A[j]]+=1; cp[A[i]*A[j]]+=1
    cur=len(cs)+len(cp); best=cur; bA=A[:]; inA=set(A)
    t0=time.process_time(); it=0; T=T0
    while True:
        if it%500==0:
            el=time.process_time()-t0
            if el>budget: break
            T=T0*(T1/T0)**(el/budget)
        it+=1
        i=rnd.randrange(N); a=A[i]
        b=cands[rnd.randrange(len(cands))] if cands else rnd.randint(1,M)
        if b in inA: continue
        # remove a
        d=0
        others=A[:i]+A[i+1:]
        for x in others+[a]:
            k=a+x; cs[k]-=1
            if cs[k]==0: d-=1; del cs[k]
            k=a*x; cp[k]-=1
            if cp[k]==0: d-=1; del cp[k]
        for x in others+[b]:
            k=b+x
            if k not in cs: d+=1; cs[k]=1
            else: cs[k]+=1
            k=b*x
            if k not in cp: d+=1; cp[k]=1
            else: cp[k]+=1
        if d<=0 or rnd.random()<math.exp(-d/T):
            A[i]=b; inA.discard(a); inA.add(b); cur+=d
            if cur<best: best=cur; bA=A[:]
        else:
            for x in others+[b]:
                k=b+x; cs[k]-=1
                if cs[k]==0: del cs[k]
                k=b*x; cp[k]-=1
                if cp[k]==0: del cp[k]
            for x in others+[a]:
                cs[a+x]+=1; cp[a*x]+=1
    assert cost(bA)==best
    return best,sorted(bA),it
if __name__=='__main__':
    mode=sys.argv[1]; seed=int(sys.argv[2]); budget=float(sys.argv[3]); M=int(sys.argv[4])
    rnd=random.Random(seed+1000)
    if mode=='rand': A=rnd.sample(range(1,M+1),N); c=None
    elif mode=='init': A=list(range(1,N+1)); c=None
    elif mode=='smooth':
        P=int(sys.argv[5]); c=[]
        for v in range(1,M+1):
            x=v
            for q in range(2,P+1):
                while x%q==0: x//=q
            if x==1: c.append(v)
        A=c[:N]; print('ncands',len(c),'seed cost',cost(A))
    b,A,it=sa(A,M,budget,seed,cands=c)
    print(mode,seed,M,'cost',b,'score',N*(N+1)-b,'iters',it,A)
