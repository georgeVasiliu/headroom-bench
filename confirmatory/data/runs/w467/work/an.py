import numpy as np
N=650
def direct(x):
    E=0;Ed=[]
    for d in range(1,N+1):
        t=0;e=0
        for i in range(d,N+1,d):
            t+=x[i];e+=t*t
        Ed.append(e)
    return E,Ed
s=''.join(open('best.txt').read().split())
x=[0]+[1 if c=='+' else -1 for c in s]
E,Ed=direct(x)
lb=[(N//d+1)//2 for d in range(1,N+1)]
print('E',E,'lb',sum(lb),'excess',E-sum(lb))
ex=sorted(((Ed[d-1]-lb[d-1],d) for d in range(1,N+1)),reverse=True)
print('worst',ex[:15])
print('nz excess count',sum(1 for e in ex if e[0]>0))
print(s)
tm=[1 if bin(i-1).count('1')%2==0 else -1 for i in range(1,N+1)]
print('diff from TM_i-1:',sum(1 for i in range(N) if x[i+1]!=tm[i]))
print('runs:',end=' ')
r=[];c=1
for i in range(1,N):
    if x[i+1]==x[i]:c+=1
    else:r.append(c);c=1
r.append(c);print(sorted(r,reverse=True)[:20], 'max run',max(r))
