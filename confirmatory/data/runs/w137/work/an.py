import sys,collections
N=650
s=''.join(c for c in open(sys.argv[1]).read() if c in '+-')
x=[0]+[1 if c=='+' else -1 for c in s]
print("len",len(s)-1)
per={}
E=0; hist=collections.Counter()
for d in range(1,N+1):
    t=0;e=0
    for i in range(d,N+1,d):
        t+=x[i]; e+=t*t; hist[t]+=1
    per[d]=e; E+=e
print("E",E)
print("hist",sorted(hist.items()))
print("top d:",sorted(per.items(),key=lambda kv:-kv[1])[:20])
print("sum first 10 d:",sum(v for k,v in per.items() if k<=10))
print("x[:80]",''.join('+' if v>0 else '-' for v in x[1:81]))
