import sys
N=47
used=[[0]*N for _ in range(N)]
lines=[l for l in open(sys.argv[1]) if l.strip()]
for i,l in enumerate(lines):
    v=list(map(int,l.split()))
    for j in range(0,14,2):
        used[v[j+1]][v[j]]=i+1
free=sum(1 for y in range(N) for x in range(N) if not used[y][x])
print("pieces",len(lines),"free",free)
for y in range(N):
    print(''.join('.' if not used[y][x] else '#' for x in range(N)))
