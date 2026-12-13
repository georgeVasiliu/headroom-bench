import json
pl=json.load(open('placements.json'))
N=47
pl=[tuple(p) for p in pl]
cellpl={}
for j,p in enumerate(pl):
    for c in p: cellpl.setdefault(tuple(c),[]).append(j)
cov=set(); cnt=0; holes=0
i=0
while i<N*N:
    c=(i%N,i//N)
    if c in cov: i+=1; continue
    placed=False
    for j in cellpl.get(c,()):
        if any(tuple(cc) in cov for cc in pl[j]): continue
        for cc in pl[j]: cov.add(tuple(cc))
        cnt+=1; placed=True; break
    if not placed:
        if holes<4: holes+=1; i+=1; continue
        break
    i+=1
print("greedy pieces",cnt,"holes",holes,"stopped at",i//N,i%N)
