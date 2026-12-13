N=650
s=''.join(c for c in open('/work/cm.txt').read() if c in '+-')
f=[0]+[1 if c=='+' else -1 for c in s]
bad=[(i,d) for i in range(1,N+1) for d in range(1,N//i+1) if f[i*d]!=f[i]*f[d]]
print("nonmult pairs",len(bad),bad[:10])
T=[];t=0
for m in range(1,N+1):
    t+=f[m];T.append(t)
W=sum((N//m)*T[m-1]**2 for m in range(1,N+1))
print("formula",W)
E=0
for d in range(1,N+1):
    tt=0
    for i in range(d,N+1,d):
        tt+=f[i]; E+=tt*tt
print("true",E)
print("E1",sum(v*v for v in T), "max|T|",max(abs(v) for v in T))
