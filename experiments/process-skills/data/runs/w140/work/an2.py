import numpy as np
N=650
s=open('best_q.txt').read().strip()
x=np.array([1 if c=='+' else -1 for c in s])
print("len",len(x))
per=[]
for d in range(1,N+1):
    M=N//d
    t=0;e=0;mx=0;nd=0
    for i in range(1,M+1):
        t+=x[i*d-1]; e+=t*t; mx=max(mx,abs(t))
        if i%2==0 and t!=0: nd+=1
    per.append((e,d,M,mx,nd))
tot=sum(p[0] for p in per)
print("total",tot)
print("LB",sum(-(-(p[2])//2) for p in per))
per.sort(reverse=True)
print("worst d: (E_d, d, M, max|W|, #nonzero-even)")
for p in per[:20]: print(p)
print("sum of excess over LB for top20:",sum(p[0]-(-(-p[2]//2)) for p in per[:20]))
# overall defect counts
totdef=sum(p[4] for p in per); totpos=sum(p[2]//2 for p in per)
print("nonzero even positions:",totdef,"of",totpos)
