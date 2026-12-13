import random,sys
N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; tot+=t*t
    return tot
def alt(): return [1 if i%2==1 else -1 for i in range(1,N+1)]
def tm():
    return [1 if bin(i).count('1')%2==0 else -1 for i in range(N)]
def rs():  # rudin shapiro
    out=[]
    a,b=1,1
    for i in range(N):
        # r_i = (-1)^{number of '11' in binary i}
        v=bin(i)[2:]; c=v.count('11'); out.append(1 if c%2==0 else -1)
    return out
# multiplicative legendre-ish: x_i = 1 if i has even number of prime factors? liouville
def liou():
    spf=list(range(N+1))
    for p in range(2,int(N**0.5)+1):
        if spf[p]==p:
            for q in range(p*p,N+1,p):
                if spf[q]==q: spf[q]=p
    res=[]
    for i in range(1,N+1):
        n=i;c=0
        while n>1:
            p=spf[n]
            while n%p==0: n//=p;c+=1
        res.append(1 if c%2==0 else -1)
    return res
random.seed(1)
print('alt',E(alt()))
print('tm',E(tm()))
print('rs',E(rs()))
print('liou',E(liou()))
print('rand',[E([random.choice([1,-1]) for _ in range(N)]) for _ in range(3)])
