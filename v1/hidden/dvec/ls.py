# dvec: permutation of 32, maximise #distinct (dj, dp) vectors. SA with swaps, incremental counter.
import sys, random, time, math
N=33
def score(p):
    return len({(j-i,p[j]-p[i]) for i in range(N) for j in range(i+1,N)})
def sa(p,budget,seed,T0=1.0,T1=0.08):
    rnd=random.Random(seed); p=list(p)
    cnt={}
    def add(i,j):   # i<j
        k=(j-i)*100+p[j]-p[i]; c=cnt.get(k,0); cnt[k]=c+1; return c==0
    def rem(i,j):
        k=(j-i)*100+p[j]-p[i]; c=cnt[k]
        if c==1: del cnt[k]; return True
        cnt[k]=c-1; return False
    for i in range(N):
        for j in range(i+1,N): add(i,j)
    cur=len(cnt); best=cur; bp=p[:]; t0=time.process_time(); it=0; T=T0
    def touch(a,b,f):
        d=0
        for x in range(N):
            if x!=a and x!=b:
                d+=f(min(a,x),max(a,x)); d+=f(min(b,x),max(b,x))
        d+=f(min(a,b),max(a,b)); return d
    while True:
        if it%500==0:
            el=time.process_time()-t0
            if el>budget or best==N*(N-1)//2: break
            T=T0*(T1/T0)**(el/budget)
        it+=1
        a,b=rnd.sample(range(N),2)
        d=-touch(a,b,rem); p[a],p[b]=p[b],p[a]; d+=touch(a,b,add)
        if d>=0 or rnd.random()<math.exp(d/T):
            cur+=d
            if cur>best: best=cur; bp=p[:]
        else:
            touch(a,b,rem); p[a],p[b]=p[b],p[a]; touch(a,b,add)
    assert score(bp)==best
    return best,bp,it
def welch(p,g,c=0):
    return [pow(g,i+c,p) for i in range(p-1)]     # perm of 1..p-1
if __name__=='__main__':
    mode=sys.argv[1]; seed=int(sys.argv[2]); budget=float(sys.argv[3])
    rnd=random.Random(seed+3)
    if mode=='rand':
        p=list(range(1,N+1)); rnd.shuffle(p); T0=1.0
    else:
        p=[int(x) for x in open(mode).read().split()]; T0=0.3
    print('start',score(p))
    b,bp,it=sa(p,budget,seed,T0=T0)
    print(mode,seed,'best',b,'iters',it,bp)
    open(f'dvec/out_{seed}_{mode.replace("/","_")}.txt','w').write(' '.join(map(str,bp))+'\n')
