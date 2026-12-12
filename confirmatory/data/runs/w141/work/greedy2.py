import random
N=650
DIV=[[] for _ in range(N+1)]
for d in range(1,N+1):
    for i in range(d,N+1,d): DIV[i].append(d)
Ld=[0]*(N+1)
for d in range(1,N+1): Ld[d]=N//d
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i];E+=t*t
    return E
def greedy(seed, alpha=0.0, noise=0.0):
    rnd=random.Random(seed)
    t=[0]*(N+1); x=[0]*(N+1)
    for i in range(1,N+1):
        A=0.0
        for d in DIV[i]:
            w=(Ld[d]+1-i//d)**alpha if alpha!=0 else 1.0
            A+=w*t[d]
        if noise: A+= rnd.gauss(0,noise)
        if A>0: xi=-1
        elif A<0: xi=1
        else: xi=rnd.choice([1,-1])
        x[i]=xi
        for d in DIV[i]: t[d]+=xi
    return x
for alpha in [0,0.5,1.0,1.5,2.0]:
    best=10**18;bx=None
    for s in range(60):
        x=greedy(s,alpha)
        e=energy(x)
        if e<best: best=e;bx=x
    print('alpha',alpha,'best',best)
    open('g_%s.txt'%alpha,'w').write(''.join('+' if v>0 else '-' for v in bx[1:])+'\n')
