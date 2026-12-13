N=650
s=open('best.txt').read().strip()
x=[1 if c=='+' else -1 for c in s]
print(len(x))
r=[]
for d in range(1,N+1):
    t=0;s2=0
    for i in range(d,N+1,d):
        t+=x[i-1];s2+=t*t
    r.append((s2,d))
print('E',sum(a for a,b in r))
r.sort(reverse=True)
print(r[:25])
print('contrib of d<=32:',sum(a for a,b in r if b<=32))
# distribution of |S|
from collections import Counter
c=Counter()
for d in range(1,N+1):
    t=0
    for i in range(d,N+1,d):
        t+=x[i-1]; c[t*t]+=1
print(sorted(c.items())[:12])
