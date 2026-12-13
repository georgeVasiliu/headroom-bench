N=650
s=open('/work/s5out.txt').read().strip()
x=[0]+[1 if c=='+' else -1 for c in s]
E=0;per={};hist={}
for d in range(1,N+1):
    t=0;e=0
    for i in range(d,N+1,d):
        t+=x[i];e+=t*t; hist[abs(t)]=hist.get(abs(t),0)+1
    per[d]=e;E+=e
print("E",E)
print("|S| hist",sorted(hist.items()))
print("contrib by |S|:", {k:v*k*k for k,v in sorted(hist.items())})
lb=sum((N//d+1)//2 for d in range(1,N+1))
print("LB",lb,"excess",E-lb)
ex=sorted(((per[d]-(N//d+1)//2,d) for d in range(1,N+1)),reverse=True)[:20]
print("top excess",ex)
print("sum excess",sum(a for a,b in ex))
