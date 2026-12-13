N=650
def profile(x):
    out=[]
    for d in range(1,N+1):
        t=0;c=0
        for i in range(d,N+1,d):
            t+=x[i-1];c+=t*t
        out.append(c)
    return out
def tm(i): return -1 if bin(i).count('1')%2 else 1
cands={
 'tm0':[tm(i-1) for i in range(1,N+1)],
 'tm1':[tm(i) for i in range(1,N+1)],
 'tm0sq':[tm((i-1)//1)*tm(0) for i in range(1,N+1)],
}
import math
def s3(i):
    c=0
    while i: c+=i%3; i//=3
    return c
cands['tm3']=[-1 if s3(i-1)%2 else 1 for i in range(1,N+1)]
for k,v in cands.items():
    p=profile(v)
    print(k, sum(p), 'top:', sorted(range(1,N+1), key=lambda d:-p[d-1])[:12])
    print('   d1..d8:',p[:8])
