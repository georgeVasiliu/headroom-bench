import sys
W=H=47
tor=[list(map(int,l.split())) for l in open('sol_14x7_0.txt') if l.strip()]
tor=[[(l[2*i],l[2*i+1]) for i in range(7)] for l in tor]
def build(ox,oy):
    pieces=[]
    for i in range(-2,5):
        for j in range(-2,9):
            for p in tor:
                cs=[(x+14*i+ox,y+7*j+oy) for x,y in p]
                if all(0<=x<W and 0<=y<H for x,y in cs): pieces.append(cs)
    # check overlap
    seen=set(); bad=0
    for cs in pieces:
        for c in cs:
            if c in seen: bad+=1
            seen.add(c)
    return pieces,seen,bad
best=None
for ox in range(14):
    for oy in range(7):
        p,s,bad=build(ox,oy)
        if bad: print("overlap!",ox,oy,bad); continue
        left=W*H-len(s)
        if best is None or left<best[0]: best=(left,ox,oy,len(p))
        print(ox,oy,"pieces",len(p),"cells",len(s),"left",left,"leftmod7",left%7)
print("best",best)
