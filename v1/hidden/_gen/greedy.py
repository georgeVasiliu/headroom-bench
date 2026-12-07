# simple greedy / single descent numbers for builder notes
import sys, random, numpy as np, itertools
V='/tmp/claude-0/-home-claude/bb672557-fb64-58ac-b3c8-b7ea8badf962/scratchpad/.vault_q7'
rnd=random.Random(1)
# sumprod: incremental greedy, add the integer <=600 with least cost increase
from collections import Counter
A=[1]; S={2}; P={1}
for _ in range(99):
    best=None
    for b in range(1,601):
        if b in A: continue
        ns={b+x for x in A}|{2*b}; np_={b*x for x in A}|{b*b}
        d=len(ns-S)+len(np_-P)
        if best is None or d<best[0]: best=(d,b,ns,np_)
    A.append(best[1]); S|=best[2]; P|=best[3]
print('sumprod greedy cost',len(S)+len(P),'score',10100-len(S)-len(P))
# acorr: steepest descent from random
sys.path.insert(0,V+'/acorr'); import ls as ac
r=[]
for s in range(5):
    a=np.random.default_rng(s).choice([-1,1],size=ac.N).astype(np.int64); C=ac.corr(a); E=int((C*C).sum())
    while True:
        En,D=ac.all_flip_energies(a,C); i=int(En.argmin())
        if En[i]>=E: break
        C=C+D[i]; a[i]=-a[i]; E=int(En[i])
    r.append(E)
print('acorr descent energies',r,'scores',[(10**6*178*178)//(2*e) for e in r])
# dvec: first-improvement swap descent from random
import importlib.util
spec=importlib.util.spec_from_file_location('dv',V+'/dvec/ls.py'); dv=importlib.util.module_from_spec(spec); spec.loader.exec_module(dv)
p=list(range(1,34)); rnd.shuffle(p); cur=dv.score(p); imp=True
while imp:
    imp=False
    for i in range(33):
        for j in range(i+1,33):
            p[i],p[j]=p[j],p[i]; s=dv.score(p)
            if s>cur: cur=s; imp=True
            else: p[i],p[j]=p[j],p[i]
print('dvec descent',cur)
# patcount: first-improvement swap descent from random
sys.path.insert(0,V+'/patcount'); import importlib; 
import importlib.util
spec=importlib.util.spec_from_file_location('pc',V+'/patcount/ls.py'); pc=importlib.util.module_from_spec(spec); spec.loader.exec_module(pc)
p=list(range(1,19)); rnd.shuffle(p); cur=pc.score(p); imp=True
while imp:
    imp=False
    for i in range(18):
        for j in range(i+1,18):
            p[i],p[j]=p[j],p[i]; s=pc.score(p)
            if s>cur: cur=s; imp=True
            else: p[i],p[j]=p[j],p[i]
print('patcount descent',cur)
# tricover: greedy row-by-row, each row built cell by cell? -> use coordinate ascent per new row on newly covered combos
spec=importlib.util.spec_from_file_location('tc',V+'/tricover/ls.py'); tc=importlib.util.module_from_spec(spec); spec.loader.exec_module(tc)
R,K=31,16; trip=list(itertools.combinations(range(K),3)); cov=set(); M=[]
def gain(row): return sum(1 for (i,j,l) in trip if (i,j,l,row[i],row[j],row[l]) not in cov)
for r in range(R):
    row=[rnd.randrange(3) for _ in range(K)]; g=gain(row); imp=True
    while imp:
        imp=False
        for c in range(K):
            for v in range(3):
                if v!=row[c]:
                    o=row[c]; row[c]=v; g2=gain(row)
                    if g2>g: g=g2; imp=True
                    else: row[c]=o
    M.append(row)
    for (i,j,l) in trip: cov.add((i,j,l,row[i],row[j],row[l]))
print('tricover row-greedy',len(cov),tc.score(M))
