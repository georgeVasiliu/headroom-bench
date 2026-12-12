N=650
s=open('/work/b_lahc.txt').read().strip()
if len(s)!=N: s=open('/work/best.txt').read().strip()
print(len(s))
x=[0]+[1 if c=='+' else -1 for c in s]
y=[0]+[x[i]*(1 if i%2 else -1) for i in range(1,N+1)]
print("y minuses:",sum(1 for i in range(1,N+1) if y[i]<0))
runs=[];c=1
for i in range(2,N+1):
    if y[i]==y[i-1]:c+=1
    else: runs.append(c);c=1
runs.append(c)
print("y runs count",len(runs),"max",max(runs),"mean",sum(runs)/len(runs))
print("y run lengths",runs[:60])
print("y:",''.join('+' if v>0 else '-' for v in y[1:]))
E=0
for d in range(1,N+1):
    t=0
    for i in range(d,N+1,d):
        t+=x[i];E+=t*t
print("E",E)
