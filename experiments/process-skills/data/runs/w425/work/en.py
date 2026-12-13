import sys
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; E+=t*t
    return E
s=open(sys.argv[1]).read()
x=[1 if c=='+' else -1 for c in s if c in '+-']
print(len(x),energy(x))
