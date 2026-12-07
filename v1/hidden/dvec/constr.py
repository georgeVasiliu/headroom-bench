# order 33 from Welch arrays: (a) p=31 (order 30) + 3 insertions, (b) p=37 (order 36) - 3 deletions; beam search
import sys, time
import numpy as np
sys.path.insert(0,'dvec'); from ls import score
def all_insertions(perm):
    n=len(perm); perm=np.array(perm); out=[]
    for pos in range(n+1):
        for val in range(1,n+2):
            q=np.where(perm>=val,perm+1,perm)
            out.append(np.concatenate([q[:pos],[val],q[pos:]]))
    return np.array(out)
def all_deletions(perm):
    perm=np.array(perm); out=[]
    for pos in range(len(perm)):
        v=perm[pos]; q=np.delete(perm,pos); out.append(np.where(q>v,q-1,q))
    return np.array(out)
def scores(P):
    n=P.shape[1]; I,J=np.triu_indices(n,1)
    code=(J-I)[None,:]*100+(P[:,J]-P[:,I]); code.sort(axis=1)
    return 1+(np.diff(code,axis=1)!=0).sum(axis=1)
def prim_roots(p):
    return [g for g in range(2,p) if len({pow(g,i,p) for i in range(p-1)})==p-1]
def beam(starts,step,nsteps,width):
    cur=starts
    for k in range(nsteps):
        nxt={}
        for q in cur:
            P=step(q); s=scores(P)
            for t in np.argsort(-s)[:4]: nxt[tuple(P[t].tolist())]=int(s[t])
        cur=[list(q) for q,_ in sorted(nxt.items(),key=lambda kv:-kv[1])[:width]]
        print(' step',k+1,'best',max(nxt.values()),'of',len(cur[0])*(len(cur[0])-1)//2,flush=True)
    return max(nxt.values()),cur[0]
t0=time.process_time()
W31=[[pow(g,i+c,31) for i in range(30)] for g in prim_roots(31) for c in range(30)]
a=beam(W31,all_insertions,3,int(sys.argv[1]) if len(sys.argv)>1 else 40); print('insert from 30:',a[0],time.process_time()-t0)
W37=[[pow(g,i+c,37) for i in range(36)] for g in prim_roots(37) for c in range(36)]
b=beam(W37,all_deletions,3,400); print('delete from 36:',b[0],time.process_time()-t0)
best=max(a,b); assert score(best[1])==best[0] and len(best[1])==33
open('dvec/welch_ext.txt','w').write(' '.join(map(str,best[1]))+'\n')
print('best',best)
