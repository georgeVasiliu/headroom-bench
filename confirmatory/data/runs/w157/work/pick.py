import glob, sys
N=178
best=None
for f in glob.glob('/work/*.txt'):
    try: t=open(f).read()
    except: continue
    s=''.join(t.split())
    if len(s)!=N or any(c not in '+-' for c in s): continue
    a=[1 if c=='+' else -1 for c in s]
    E=sum(sum(a[i]*a[i+k] for i in range(N-k))**2 for k in range(1,N))
    if best is None or E<best[0]: best=(E,f)
print(best)
if best:
    s=''.join(open(best[1]).read().split())
    open('/work/solution.txt','w').write(s+'\n')
    print('wrote E=',best[0],'score=',15842000000//best[0])
