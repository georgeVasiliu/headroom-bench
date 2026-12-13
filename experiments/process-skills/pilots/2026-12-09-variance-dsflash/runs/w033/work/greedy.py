import random
N=23
P=N*N
tri=set()
for x in range(N):
    for y in range(N):
        for dx in range(-N,N+1):
            for dy in range(-N,N+1):
                if dx==0 and dy==0: continue
                cx,cy=x+3*dx,y+3*dy
                if 0<=cx<N and 0<=cy<N:
                    tri.add(tuple(sorted([x*N+y,(x+dx)*N+(y+dy),cx*N+cy])))
tri=list(tri)
tl=[[] for _ in range(P)]
for i,t in enumerate(tri):
    for p in t: tl[p].append(i)
cnt=[0]*len(tri)
S=[True]*P
for i,t in enumerate(tri): cnt[i]=3
viol=len(tri)
import heapq
def remove(p):
    global viol
    S[p]=False
    for t in tl[p]:
        if cnt[t]==3: viol-=1
        cnt[t]-=1
# greedy: repeatedly remove the point with max viol involvement
while viol>0:
    best=None;bv=-1
    for p in range(P):
        if not S[p]: continue
        c=sum(1 for t in tl[p] if cnt[t]==3)
        if c>bv: bv=c;best=p
    remove(best)
print("greedy size",sum(S),"viol",viol)
