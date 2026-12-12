import sys
N=650
s=''.join(open(sys.argv[1]).read().split())
x=[0]+[1 if c=='+' else -1 for c in s]
E=0
for d in range(1,N+1):
    t=0
    for i in range(d,N+1,d):
        t+=x[i]; E+=t*t
print('E',E,'score',10**9//E)
