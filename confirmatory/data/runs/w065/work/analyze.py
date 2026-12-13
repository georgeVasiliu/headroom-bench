import sys
s=open(sys.argv[1]).read().replace('\n','').replace(' ','')
x=[0]+[1 if c=='+' else -1 for c in s]
N=650
E=0; per={}
maxabs=0; hist={}
for d in range(1,N+1):
    t=0; e=0
    for i in range(d,N+1,d):
        t+=x[i]; e+=t*t; hist[t]=hist.get(t,0)+1; maxabs=max(maxabs,abs(t))
    per[d]=e; E+=e
print("E",E,"maxabs",maxabs)
print("hist",sorted(hist.items()))
items=sorted(per.items(),key=lambda kv:-kv[1])[:15]
print("top d contributions:",items)
# cumulative by d ranges
import itertools
print("sum d<=10",sum(per[d] for d in range(1,11)))
print("sum d<=50",sum(per[d] for d in range(1,51)))
print("LB",sum(-(-(N//d)//2) for d in range(1,N+1)))
