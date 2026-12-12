N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            tot+=t*t
    return tot
alt=[1 if i%2==0 else -1 for i in range(1,N+1)]
print("alt",E(alt))
import random
random.seed(1)
b=min((E([random.choice([1,-1]) for _ in range(N)]) for _ in range(3)))
print("rand",b)
# count of odd-m pairs
cnt=0
for d in range(1,N+1):
    k=N//d
    cnt+= (k+1)//2
print("oddm pairs",cnt)
# lower bound sum ceil(k/2)
print("sum ceil(k/2)",sum(((N//d)+1)//2 for d in range(1,N+1)))
