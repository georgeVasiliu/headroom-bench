import numpy as np, itertools, random, sys, time

N=20
ar=np.arange(N)

def count_all(L):
    pos=np.argsort(L,axis=1)
    tot=0
    for i in range(N):
        P=pos[:,L[i]]
        PP=np.take_along_axis(P,P,axis=1)
        cnt=((PP==ar).sum(axis=1))//2
        tot+=int(cnt[i+1:].sum())
    return tot

def group_table(elems, op):
    idx={e:i for i,e in enumerate(elems)}
    L=np.zeros((N,N),dtype=np.int64)
    for i,e in enumerate(elems):
        for j,f in enumerate(elems):
            L[i,j]=idx[op(e,f)]
    return L

def d20():
    els=[(a,b) for a in range(2) for b in range(10)]
    def op(x,y):
        a,b=x; c,d=y
        return ((a+c)%2,(b+(d if a==0 else -d))%10)
    return group_table(els,op)

def z2z10():
    els=[(a,b) for a in range(2) for b in range(10)]
    def op(x,y):
        return ((x[0]+y[0])%2,(x[1]+y[1])%10)
    return group_table(els,op)

def frob():
    # Z5 : Z4 with Z4 acting by inversion
    els=[(x,i) for i in range(4) for x in range(5)]
    def op(u,v):
        x,i=u; y,j=v
        yy = y if i%2==0 else (-y)%5
        return ((x+yy)%5,(i+j)%4)
    return group_table(els,op)

def z20():
    els=list(range(20))
    return group_table(els,lambda x,y:(x+y)%20)

if __name__=='__main__':
    for name,f in [('Z20',z20),('Z2xZ10',z2z10),('Frob',frob),('D20',d20)]:
        L=f()
        print(name,count_all(L))
