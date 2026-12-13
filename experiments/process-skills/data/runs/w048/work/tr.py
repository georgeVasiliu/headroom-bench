import numpy as np
N=178
def Eof(s):
    s=np.asarray(s,dtype=np.int64); c=np.correlate(s,s,'full')[len(s)-1:]
    return int((c[1:]**2).sum())
def primes(a,b): return [p for p in range(a,b) if all(p%q for q in range(2,int(p**0.5)+1))]
best=(10**9,None,None)
def consider(s,tag):
    global best
    e=Eof(s)
    if e<best[0]: best=(e,list(s),tag); print('new',e,round(N*N/(2*e),3),tag,flush=True)
pats=[]
pats.append(('id',[1]*N))
pats.append(('alt',[(-1)**i for i in range(N)]))
pats.append(('p4a',[1 if (i//1)%4 in (0,1) else -1 for i in range(N)]))
pats.append(('p4b',[1 if i%2==0 else -1 for i in range(N)]))
for per in (3,5):
    for mask in range(1<<per):
        if mask==0: continue
        p=[1 if (mask>>(i%per))&1 else -1 for i in range(N)]
        pats.append(('p%d_%d'%(per,mask),p))
print('patterns',len(pats))
for p in primes(101,401):
    qr=set((i*i)%p for i in range(1,p))
    leg=[1 if (i%p) in qr else -1 for i in range(p)]
    for z in (1,-1):
        L=leg[:]; L[0]=z
        for r in range(p):
            base=[L[(r+i)%p] for i in range(N)]
            for nm,pt in pats:
                consider([base[i]*pt[i] for i in range(N)],('leg',p,z,r,nm))
print('BEST',best[0],N*N/(2*best[0]),best[2])
open('/work/tr.txt','w').write(''.join('+' if v>0 else '-' for v in best[1])+'\n')
