exec(open('pat2.py').read().split('best=(0,None)')[0])
badx=set(); bady=set()
for p in pieces:
    xs=[x for x,y in p]; ys=[y for x,y in p]
    a,b=min(xs),max(xs); c,d=min(ys),max(ys)
    for t in range(a+1,b+1): badx.add(t%7)
    for t in range(c+1,d+1): bady.add(t%14)
print("badx residues mod7:",sorted(badx))
print("bady residues mod14:",sorted(bady))
print("safe x:",[r for r in range(7) if r not in badx])
print("safe y:",[r for r in range(14) if r not in bady])
