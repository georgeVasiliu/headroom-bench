exec(open('/work/cell2.py').read().split('random.seed')[0])
import random,sys
random.seed(int(sys.argv[1]))
C5=[frozenset(x) for x in itertools.combinations(range(7),5) if runs_of(x) and len(runs_of(x))==2]
DOM=CAND+CAND3+C5
order=sorted(range(C),key=lambda i:(cells[i][0],cells[i][1]))
def ok(c,X,ass):
    cnt={}
    for j in NB[c]:
        Y=ass[j]
        if Y is None: continue
        s=X&Y
        if len(s)!=1: return False
        for v in s: cnt[v]=cnt.get(v,0)+1
    e=endslots(X)
    for v,k in cnt.items():
        if k>e.get(v,0): return False
    return True
def dfs(i,ass):
    if i==C:
        p=build(ass)
        if p and check(p):
            open('/work/cell.txt','w').write(''.join("%d %d %d\n"%v for v in p));print("VALID",len(p));sys.exit(0)
        return
    c=order[i];cands=DOM[:];random.shuffle(cands)
    for X in cands:
        if ok(c,X,ass):
            ass[c]=X;dfs(i+1,ass);ass[c]=None
dfs(0,[None]*C);print("none")
