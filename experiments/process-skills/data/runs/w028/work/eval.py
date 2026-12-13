import sys
N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            tot+=t*t
    return tot
def fmt(x): return ''.join('+' if v>0 else '-' for v in x)
if __name__=='__main__':
    # alternating
    alt=[1 if i%2==1 else -1 for i in range(N)]
    print('alt',E(alt))
    # thue-morse
    tm=[1 if bin(i).count('1')%2==0 else -1 for i in range(N)]
    print('tm',E(tm))
    # liouville
    spf=list(range(N+1))
    lam=[0]*(N+1)
    lam[1]=1
    for n in range(2,N+1):
        p=spf[n]
        lam[n]=-lam[n//p]
    for n in range(2,N+1):
        if spf[n]==n:
            for m in range(n*n,N+1,n):
                if spf[m]==m: spf[m]=n
    # redo properly
    spf=list(range(N+1))
    for i in range(2,int(N**0.5)+1):
        if spf[i]==i:
            for j in range(i*i,N+1,i):
                if spf[j]==j: spf[j]=i
    lam=[0]*(N+1); lam[1]=1
    for n in range(2,N+1):
        lam[n]=-lam[n//spf[n]]
    print('liouville',E(lam[1:]))
    S=0;mx=0
    for m in range(1,N+1):
        S+=lam[m]; mx=max(mx,abs(S))
    print('max |L| up to 650',mx,'L(650)',S)
    # lower bound parity
    lb=sum((650//d+1)//2 for d in range(1,N+1))
    print('parity lower bound',lb)
    import random
    random.seed(1)
    vals=[E([random.choice([1,-1]) for _ in range(N)]) for _ in range(3)]
    print('random',vals)
