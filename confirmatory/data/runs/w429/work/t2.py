N=650
def contrib(x):
    res=[]
    for d in range(1,N+1):
        t=0;e=0
        for i in range(d-1,N,d):
            t+=x[i]; e+=t*t
        res.append((e,d))
    return res
def tm(n):
    return -1 if bin(n).count('1')&1 else 1
def E(x):
    return sum(c for c,d in contrib(x))
x=[tm(i) for i in range(N)]
c=sorted(contrib(x),reverse=True)
print("tm0 E=",sum(a for a,b in c))
print(c[:25])
print("sum lower bound:", sum((650//d+1)//2 for d in range(1,N+1)))
