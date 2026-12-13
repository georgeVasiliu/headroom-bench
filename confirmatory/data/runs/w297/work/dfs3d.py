import random, time, sys
from lib import build, to_text
DIMS=(7,8,9)
TL=float(sys.argv[1]); rng=random.Random(int(sys.argv[2]) if len(sys.argv)>2 else 0)
n,M,C = build(DIMS)
pc=int.bit_count
t0=time.time()
best=[]
sys.setrecursionlimit(5000)
class TO(Exception): pass
def complete(cur,forb,vis,path):
    # greedy LCV completion, returns path (appends)
    while True:
        cand = M[cur] & ~forb & ~vis
        if not cand: return
        bs=None;bi=-1;c=cand
        while c:
            b=c&-c;i=b.bit_length()-1;c^=b
            sc=-pc(M[i]&~forb&~vis)+rng.random()*0.3
            if bs is None or sc>bs: bs=sc;bi=i
        path.append(bi);forb|=M[cur];vis|=1<<bi;cur=bi
nodes=0
def dfs(cur,forb,vis,path):
    global best,nodes
    nodes+=1
    if len(path)>len(best):
        best=path[:]
        open('best3d.txt','w').write(to_text(best,C))
        print("len",len(best),"t",round(time.time()-t0,2),"nodes",nodes,flush=True)
    if nodes%5000==0 and time.time()-t0>TL: raise TO
    cand = M[cur] & ~forb & ~vis
    if not cand: return
    lst=[];c=cand
    while c:
        b=c&-c;i=b.bit_length()-1;c^=b
        lst.append((-pc(M[i]&~forb&~vis),rng.random(),i))
    lst.sort()
    for _,_,i in lst:
        dfs(i,forb|M[cur],vis|(1<<i),path+[i])
try:
    while True:
        s=rng.randrange(n)
        dfs(s,0,1<<s,[s])
except TO: pass
print("final",len(best),"nodes",nodes)
