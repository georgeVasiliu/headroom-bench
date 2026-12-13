import sys, os, glob
N=650
def energy_from_file(p):
    s=''.join(open(p).read().split())
    if len(s)!=N: return None
    x=[0]+[1 if c=='+' else -1 for c in s]
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
best=None;bestp=None
for p in sys.argv[1:]:
    e=energy_from_file(p)
    print(p,e)
    if e is not None and (best is None or e<best): best=e;bestp=p
print('BEST',bestp,best)
if bestp and bestp!='solution.txt':
    open('solution.txt','w').write(''.join(open(bestp).read().split())+'\n')
    print('copied to solution.txt')
