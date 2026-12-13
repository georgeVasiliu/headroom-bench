import sys
N=650
def E(x):
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; e+=t*t
    return e
def tm():
    return [1 if bin(i).count('1')%2==0 else -1 for i in range(N)]
def pd():  # period doubling
    return [1 if (bin(i).count('1'))%2==0 else -1 for i in range(N)]
cur=open('solution.txt').read()
cur=[1 if c=='+' else -1 for c in cur if c in '+-']
print("cur",len(cur),E(cur))
x=tm(); print("thuemorse",E(x))
# LB1
lb=sum(N//m for m in range(1,N+1) if m%2==1)
print("LB1",lb, "score",10**9//lb)
import random
random.seed(1)
print("random",E([random.choice([1,-1]) for _ in range(N)]))
