import random, time, sys
from lib import build, to_text
DIMS = tuple(int(a) for a in sys.argv[1].split(','))
TL = float(sys.argv[2])
n, M, C = build(DIMS)
pc = int.bit_count
rng = random.Random(int(sys.argv[3]) if len(sys.argv)>3 else 0)
t0 = time.time()
best = []
nodes = 0
sys.setrecursionlimit(10000)
def greedy_from(cur, forb, vis, path):
    # extend greedily
    while True:
        cand = M[cur] & ~forb & ~vis
        if not cand: return path
        bestsc=None; bi=-1
        c=cand
        while c:
            b=c&-c; i=b.bit_length()-1; c^=b
            sc = -pc(M[i] & ~forb & ~vis) + rng.random()*0.1
            if bestsc is None or sc>bestsc: bestsc=sc; bi=i
        path.append(bi); forb |= M[cur]; vis |= 1<<bi; cur=bi
    return path
def dfs(cur, forb, vis, path):
    global best, nodes
    nodes += 1
    if len(path) > len(best):
        best = path[:]
        print("len", len(best), "t", round(time.time()-t0,2), flush=True)
    if nodes % 20000 == 0 and time.time()-t0 > TL: raise TimeoutError
    cand = M[cur] & ~forb & ~vis
    if not cand: return
    lst = []
    c = cand
    while c:
        b=c&-c; i=b.bit_length()-1; c^=b
        lst.append((-pc(M[i] & ~forb & ~vis), rng.random(), i))
    lst.sort()
    for _,_,i in lst:
        dfs(i, forb | M[cur], vis | (1<<i), path+[i])
try:
    # random restarts
    while True:
        s = rng.randrange(n)
        dfs(s, 0, 1<<s, [s])
except TimeoutError:
    pass
print("final", len(best), "nodes", nodes)
open('best2d.txt','w').write(to_text(best,C))
