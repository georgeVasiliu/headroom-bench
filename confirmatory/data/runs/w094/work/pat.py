import sys
from collections import defaultdict
DIMS=(7,8,9)
N=7*8*9
def vid(x,y,z): return (x*8+y)*9+z
adj=[[] for _ in range(N)]
for x in range(7):
 for y in range(8):
  for z in range(9):
   v=vid(x,y,z)
   for dx,dy,dz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
    adj[v].append(vid((x+dx)%7,(y+dy)%8,(z+dz)%9))
best=None
for k in range(2,13):
 for a in range(k):
  for b in range(k):
   for c in range(k):
    if a==0 and b==0 and c==0: continue
    S=[v for v in range(N) if (a*(v//72)+b*((v//9)%8)+c*(v%9))%k!=0]
    Ss=set(S)
    # check max degree
    ok=True
    for v in S:
     d=sum(1 for u in adj[v] if u in Ss)
     if d>2: ok=False;break
    if not ok: continue
    # components: find longest path component (each component is path or cycle)
    seen=set();bestlen=0
    for v in S:
     if v in seen: continue
     # BFS component
     comp=[];st=[v];seen.add(v)
     while st:
      w=st.pop();comp.append(w)
      for u in adj[w]:
       if u in Ss and u not in seen: seen.add(u);st.append(u)
     # is it a path or cycle
     degs=[sum(1 for u in adj[w] if u in Ss) for w in comp]
     if max(degs)<=2:
      L=len(comp)
      if min(degs)==1: plen=L
      else: plen=L-1
      if plen>bestlen: bestlen=plen
    if best is None or bestlen>best[0]:
     best=(bestlen,k,a,b,c,len(S))
     print('best',best,flush=True)
print('FINAL',best)
