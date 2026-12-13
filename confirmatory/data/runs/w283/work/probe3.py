import math
N=650
def hist(x):
    E=0;h={};mx=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1];E+=t*t;h[abs(t)]=h.get(abs(t),0)+1;mx=max(mx,abs(t))
    return E,h,mx
al=0.270820000000003
x=[1 if int(math.floor(i*al+0.5))%2==0 else -1 for i in range(1,N+1)]
E,h,mx=hist(x)
print(E,mx,sorted(h.items()))
