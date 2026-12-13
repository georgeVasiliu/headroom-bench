import sys
N=47
g=[['.']*N for _ in range(N)]
for ln in open(sys.argv[1]):
    t=ln.split()
    if not t: continue
    v=list(map(int,t))
    for i in range(0,14,2):
        g[v[i+1]][v[i]]='#'
free=[(x,y) for y in range(N) for x in range(N) if g[y][x]=='.']
print("pieces",sum(1 for ln in open(sys.argv[1]) if ln.split()),"free",len(free))
for y in range(N):
    print(''.join(g[y]))
