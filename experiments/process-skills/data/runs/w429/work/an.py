import numpy as np
N=650
def per_d(x):
    res=[]
    for d in range(1,N+1):
        t=0;e=0;mx=0
        for i in range(d-1,N,d):
            t+=x[i]; e+=t*t; mx=max(mx,abs(t))
        res.append((e,d,mx))
    return res
s=[c for c in open('best.txt').read() if c in '+-']
x=[1 if c=='+' else -1 for c in s]
r=per_d(x)
tot=sum(a for a,b,c in r)
print("E",tot)
sr=sorted(r,reverse=True)
print("top20 (E,d,maxabs):",sr[:20])
print("sum of top 10:",sum(a for a,b,c in sr[:10]))
print("maxabs distribution:",sorted([c for a,b,c in r])[-10:])
print("num d with maxabs<=1:",sum(1 for a,b,c in r if c<=1))
print("num d with maxabs<=2:",sum(1 for a,b,c in r if c<=2))
print("x:",''.join('+' if v>0 else '-' for v in x)[:130])
