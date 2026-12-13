import random, sys
D=(7,8,9)
def idx(x,y,z): return x*72+y*9+z
N=504
nbr=[0]*N
for x in range(7):
    for y in range(8):
        for z in range(9):
            v=idx(x,y,z); m=0
            for d in (1,-1):
                m|=1<<idx((x+d)%7,y,z)
                m|=1<<idx(x,(y+d)%8,z)
                m|=1<<idx(x,y,(z+d)%9)
            nbr[v]=m
random.seed(1)
def grow(path,S,end_first=None):
    while True:
        cands=[]
        for end in (0,1):
            v=path[0] if end==0 else path[-1]
            c=nbr[v]&~S
            while c:
                b=c&-c; w=b.bit_length()-1; c^=b
                if (nbr[w]&S)==(1<<v): cands.append((end,w))
        if not cands: return
        end,w=random.choice(cands)
        if end==0: path.insert(0,w)
        else: path.append(w)
        S|=1<<w
best=[]
import time
t0=time.time()
while time.time()-t0<5:
    s=random.randrange(N)
    path=[s]; S=1<<s
    grow(path,S)
    if len(path)>len(best): best=path[:]; print(len(best),file=sys.stderr)
print(len(best))
