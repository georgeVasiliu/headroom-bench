P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
 mx=min(x for x,y in c);my=min(y for x,y in c)
 return tuple(sorted((x-mx,y-my) for x,y in c))
S=set();c=list(P)
for _ in range(4):
 c=[(y,-x) for x,y in c]
 S.add(norm(c));S.add(norm([(-x,y) for x,y in c]))
S=list(S)
print(S)
def tile(W,H,limit=1):
 pls=[]
 for s in S:
  w=max(x for x,y in s)+1;h=max(y for x,y in s)+1
  for y in range(H-h+1):
   for x in range(W-w+1):
    cells=tuple(sorted((x+a)*H+y+b for a,b in s))
    pls.append(cells)
 by=[[] for _ in range(W*H)]
 for p in pls:
  for c in p:by[c].append(p)
 sol=[]; used=set();ans=[]
 def rec():
  if len(used)==W*H:
   ans.append(sol.copy());return len(ans)>=limit
  c=min((c for c in range(W*H) if c not in used),key=lambda c:sum(all(z not in used for z in p) for p in by[c]))
  for p in by[c]:
   if all(z not in used for z in p):
    used.update(p);sol.append(p)
    if rec():return True
    sol.pop()
    for z in p:used.remove(z)
  return False
 rec();return ans
for w,h in [(7,3),(7,4),(7,7),(8,7),(7,5),(14,4),(7,2),(14,3)]:
 a=tile(w,h)
 print(w,h,len(a))
 if a:
  for p in a[0]:print(sorted((z//h,z%h) for z in p))
