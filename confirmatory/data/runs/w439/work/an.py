import math
N=650
def per_d(x):
    out=[]
    for d in range(1,N+1):
        t=0;e=0
        for i in range(d,N+1,d):
            t+=x[i-1]; e+=t*t
        out.append(e)
    return out
x=[1 if math.floor(i*0.1875+0.5)%2==0 else -1 for i in range(1,N+1)]
p=per_d(x)
print("total",sum(p))
for d in range(1,40):
    print(d, p[d-1], "L",N//d)
print("sum d>=40", sum(p[39:]))
# best LS result
s=open('best.txt').read().strip()
y=[1 if c=='+' else -1 for c in s]
q=per_d(y)
print("LS total",sum(q))
for d in range(1,40): print(d,q[d-1],p[d-1])
print("sum d>=40",sum(q[39:]))
# pattern of rot2
print(''.join('+' if v>0 else '-' for v in x[:64]))
