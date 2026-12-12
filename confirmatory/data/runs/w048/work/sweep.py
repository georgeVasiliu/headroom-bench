import numpy as np, itertools, random
N=178
def Eof(s):
    s=np.asarray(s,dtype=np.int64)
    c=np.correlate(s,s,'full')[len(s)-1:]
    return int((c[1:]**2).sum())
def primes(a,b):
    return [p for p in range(a,b) if all(p%q for q in range(2,int(p**0.5)+1))]
best=(10**9,None,None)
def consider(s,tag):
    global best
    e=Eof(s)
    if e<best[0]:
        best=(e,list(s),tag)
        print('new best',e,N*N/(2*e),tag,flush=True)

# A. Legendre rotations/truncations
for p in primes(101,401):
    qr=set((i*i)%p for i in range(1,p))
    leg=[1 if (i%p) in qr else -1 for i in range(p)]
    for z in (1,-1):
        L=leg[:]; L[0]=z
        for r in range(p):
            consider([L[(r+i)%p] for i in range(N)],('leg',p,z,r))
print('A done',best[0])

# B. Turyn construction from m=89
m=89
qr=set((i*i)%m for i in range(1,m))
leg=[1 if (i%m) in qr else -1 for i in range(m)]
for z in (1,-1):
    L=leg[:]; L[0]=z
    for r in range(m):
        x=[L[(r+i)%m] for i in range(m)]
        xs=[((-1)**i)*x[i] for i in range(m)]
        consider(x+xs,('turyn',z,r,0))
        consider(xs+x,('turyn',z,r,1))
        consider(x+[-v for v in xs],('turyn',z,r,2))
        consider([-v for v in xs]+x,('turyn',z,r,3))
print('B done',best[0])

# C. interleaving of two length-89 legendre rotations
cands=[]
for z1 in (1,-1):
    L1=leg[:]; L1[0]=z1
    for z2 in (1,-1):
        L2=leg[:]; L2[0]=z2
        for r1 in range(0,m,1):
            b=[L1[(r1+i)%m] for i in range(m)]
            for r2 in range(0,m,1):
                c=[L2[(r2+i)%m] for i in range(m)]
                s=[0]*(2*m)
                s[0::2]=b; s[1::2]=c
                consider(s,('inter',z1,z2,r1,r2))
print('C done',best[0])

# D. m-sequences length 127
def mseq(taps,deg):
    # LFSR with feedback from taps
    st=[1]*deg
    out=[]
    for _ in range((1<<deg)-1):
        out.append(st[-1])
        fb=0
        for t in taps: fb^=st[t]
        st=[fb]+st[:-1]
    return out
prims7=[[7,6],[7,5],[7,4,3,2],[7,6,5,4,3,2],[7,3],[7,6,5,4],[7,2],[7,6,3,2],[7,4,3,2],[7,5,3,2]]
def mseqs(deg,tapsets):
    res=[]
    for taps in tapsets:
        st=[1]*deg; out=[]
        for _ in range((1<<deg)-1):
            out.append(st[-1])
            fb=0
            for t in taps: fb^=st[t]
            st=[fb]+st[:-1]
        res.append(out)
    return res
for seq in mseqs(7,prims7):
    base=[1 if b else -1 for b in seq]
    L=len(base)
    for sgn in (1,-1):
        for r in range(L):
            consider([sgn*base[(r+i)%L] for i in range(N)],('m7',sgn,r))
print('D done',best[0])

# E. Rudin-Shapiro lengths 64,128,256
def rs(k):
    a=[1]; b=[1]
    for _ in range(k):
        na=a+[v for v in b]; nb=a+[-v for v in b]
        a,b=na,nb
    return a
for k in (6,7,8):
    base=rs(k); L=len(base)
    for sgn in (1,-1):
        for r in range(L):
            consider([sgn*base[(r+i)%L] for i in range(N)],('rs',k,sgn,r))
print('E done',best[0])

# F. best-p legendre with k random flips
p=163
qr=set((i*i)%p for i in range(1,p))
leg=[1 if (i%p) in qr else -1 for i in range(p)]
random.seed(1)
for trial in range(20000):
    z=random.choice((1,-1)); L=leg[:]; L[0]=z
    r=random.randrange(p)
    s=[L[(r+i)%p] for i in range(N)]
    for _ in range(random.choice((1,1,2,2,3))):
        j=random.randrange(N); s[j]=-s[j]
    consider(s,('legflip',p,r))
print('F done',best[0])
print('BEST',best[0],N*N/(2*best[0]),best[2])
open('/work/struct.txt','w').write(''.join('+' if v>0 else '-' for v in best[1])+'\n')
