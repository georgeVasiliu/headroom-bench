N=650
def per_d(x):
    res=[]
    for d in range(1,N+1):
        t=0;s=0
        for i in range(d,N+1,d):
            t+=x[i-1]; s+=t*t
        res.append(s)
    return res
def E(x): return sum(per_d(x))
tm=[1 if bin(i).count('1')%2==0 else -1 for i in range(N)]
r=per_d(tm)
print('TM total',sum(r))
for d in range(1,40): print(d,650//d,r[d-1])
print('sum d>40',sum(r[40:]))
