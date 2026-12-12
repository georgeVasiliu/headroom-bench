N=650
s=open('/work/best.txt').read().strip()
x=[0]+[1 if c=='+' else -1 for c in s]
print("len",len(s))
E=0; per={}
for d in range(1,N+1):
    t=0;e=0
    for i in range(d,N+1,d):
        t+=x[i];e+=t*t
    per[d]=e;E+=e
print("E",E)
top=sorted(per.items(),key=lambda kv:-kv[1])[:15]
print("top chains",top)
print("d=1 contrib",per[1])
# print sequence in blocks of 50
for i in range(0,N,50):
    print(''.join(s[i:i+50]))
# count runs
runs=[]
c=1
for i in range(1,N):
    if s[i]==s[i-1]: c+=1
    else: runs.append(c);c=1
runs.append(c)
print("runs",runs)
# autocorrelation
import statistics
for lag in [2,4,8,16,32]:
    agree=sum(1 for i in range(0,N-lag) if x[i+1]==x[i+1+lag])
    print("lag",lag,"agree frac",agree/(N-lag))
