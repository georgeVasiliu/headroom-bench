import random
N=650
def rowsE(x):
    x=[0]+list(x)
    out=[]
    for d in range(1,N+1):
        t=0;s=0
        for i in range(d,N+1,d):
            t+=x[i];s+=t*t
        out.append(s)
    return out
random.seed(1)
rnd=[random.choice([1,-1]) for _ in range(N)]
r=rowsE(rnd)
print("total",sum(r))
print("first 15 rows",r[:15])
print("expectation T(650)",650*651//2)
