PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
def orientations():
    s=set(); cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
ors=orientations()
print("num orientations",len(ors))
for sh in ors:
    A=[c for c in sh if c[0]%2==0 and c[1]%2==0]
    B=[c for c in sh if c[0]%2==0 and c[1]%2==1]
    C=[c for c in sh if c[0]%2==1 and c[1]%2==0]
    D=[c for c in sh if c[0]%2==1 and c[1]%2==1]
    bx=max(c[0] for c in sh); by=max(c[1] for c in sh)
    print("shape",sh,"A",A,"B",B,"C",C,"D",D,"bbox",bx,by)
