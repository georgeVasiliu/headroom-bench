import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
shapes={}
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
S=[];cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    for v in (cur,[(-x,y) for (x,y) in cur]):
        n=norm(v)
        if n not in S: S.append(n)
lines=[]
for ln in open(sys.argv[1]):
    t=ln.split()
    if not t: continue
    s=int(t[0]); ox=int(t[1]); oy=int(t[2])
    cells=[(ox+a,oy+b) for a,b in S[s]]
    lines.append(' '.join('%d %d'%c for c in cells))
open(sys.argv[2],'w').write('\n'.join(lines)+'\n')
print(len(lines))
