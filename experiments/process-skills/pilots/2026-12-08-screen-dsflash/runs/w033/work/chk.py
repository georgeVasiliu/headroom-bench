import sys
N=650
def E(s):
    x=[0]+[1 if c=='+' else -1 for c in s]
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; tot+=t*t
    return tot
s=open('best.txt').read().replace('\n','')
print(len(s),E(s))
