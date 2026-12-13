import sys
sys.setrecursionlimit(10000)
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(shapes)

def solve(W,H,limit=1):
    N=W*H
    full=(1<<N)-1
    placements=[]
    for s in SH:
        sw=max(p[0] for p in s)+1; sh=max(p[1] for p in s)+1
        for dx in range(W-sw+1):
            for dy in range(H-sh+1):
                m=0
                for (x,y) in s: m|=1<<((dy+y)*W+dx+x)
                placements.append(m)
    placements=sorted(set(placements))
    sols=[]
    def rec(mask, acc):
        if len(sols)>=limit: return
        if mask==full:
            sols.append(list(acc)); return
        # first empty cell
        inv=(~mask)&full
        low=inv & -inv
        i=low.bit_length()-1
        for m in placements:
            if m & low and not (m & mask):
                acc.append(m); rec(mask|m,acc); acc.pop()
                if len(sols)>=limit: return
    rec(0,[])
    return sols

if __name__=='__main__':
    for (W,H) in [(7,3),(7,6),(7,9),(7,12),(7,15),(7,18),(7,21),(14,3),(14,6),(21,3),(4,7),(8,7),(12,7),(16,7),(20,7),(5,7),(10,7),(6,7)]:
        s=solve(W,H,1)
        print(W,H,'OK' if s else 'NO')
