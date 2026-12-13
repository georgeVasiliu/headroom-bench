import itertools,random
exec(open('/work/w/blocks.py').read().split('A=dih(10)')[0])
import random
def randlat(n,steps=400,seed=0):
    random.seed(seed)
    L=cyc(n)
    # random latin via repeated random row-cycle switches
    for _ in range(steps):
        r1,r2=random.sample(range(n),2)
        # ratio cycles
        inv=[0]*n
        for c in range(n): inv[L[r2][c]]=c
        nxt=[inv[L[r1][c]] for c in range(n)]
        vis=[0]*n; cyc_list=[]
        for s in range(n):
            if not vis[s]:
                cy=[];
                c=s
                while not vis[c]: vis[c]=1; cy.append(c); c=nxt[c]
                cyc_list.append(cy)
        for cy in cyc_list:
            if len(cy)==n: continue
            if random.random()<0.5:
                for c in cy: L[r1][c],L[r2][c]=L[r2][c],L[r1][c]
    return L
cands=[]
A=dih(10); cands.append(('D10',A)); cands.append(('Z10',cyc(10)))
cands.append(('invD10',invrows(A))); cands.append(('invZ10',invrows(cyc(10))))
cands.append(('D10T',[[A[c][r] for c in range(10)] for r in range(10)]))
for s in range(4):
    R=randlat(10,600,s); cands.append(('rnd%d'%s,R))
best=(0,None)
for (na,Aa),(nb,Bb),(nc,Cc),(nd,Dd) in itertools.product(cands,cands,cands,cands):
    L=build(Aa,Bb,Cc,Dd)
    if not checklat(L): continue
    t=count(L)
    if t>best[0]: best=(t,(na,nb,nc,nd,L))
print("best",best[0],best[1][:4])
open('/work/w/blockbest.txt','w').write('\n'.join(' '.join(map(str,row)) for row in best[1][4])+'\n')
