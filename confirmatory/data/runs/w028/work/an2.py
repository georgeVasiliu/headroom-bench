N=650
s=open('best.txt').read().strip()
x=[1 if c=='+' else -1 for c in s]
tot=0
rows=[]
for d in range(1,N+1):
    t=0;c=0;prof=[]
    for i in range(d,N+1,d):
        t+=x[i-1];c+=t*t;prof.append(t)
    ideal=(650//d+1)//2
    rows.append((c-ideal,c,ideal,d,prof))
    tot+=c
print('E',tot)
rows.sort(reverse=True)
print('worst excess chains (excess,cost,ideal,d):')
for r in rows[:20]: print(r[0],r[1],r[2],r[3])
print('total ideal',sum(r[2] for r in rows))
# d=1 profile
t=0;prof=[]
for i in range(1,N+1):
    t+=x[i-1];prof.append(t)
print('S(1,m):',prof[:80])
from collections import Counter
print(Counter(prof))
print('seq:',s[:130])
