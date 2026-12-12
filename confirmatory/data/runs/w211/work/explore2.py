import random, math
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            E+=t*t
    return E
random.seed(7)
vals=[]
for _ in range(20):
    vals.append(energy([random.choice([1,-1]) for _ in range(N)]))
print(sorted(vals))
# sum A^2
s=0
for i in range(1,N+1):
    for k in range(i+1,N+1):
        g=math.gcd(i,k); a=0
        for d in range(1,g+1):
            if g%d==0: a+= N//d - k//d + 1
        s+=a*a
print("sumA2", s, "sd", 2*math.sqrt(s))
