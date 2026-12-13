P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
orients=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    orients.add(norm(cur)); orients.add(norm([(-x,y) for x,y in cur]))
orients=sorted(orients)
print("orientations:")
for o in orients: print(o)

def placements_in(x0,y0,W,H):
    out=[]
    for o in orients:
        for dx in range(x0,x0+W):
            for dy in range(y0,y0+H):
                cs=[(x+dx,y+dy) for x,y in o]
                if all(x0<=x<x0+W and y0<=y<y0+H for x,y in cs):
                    out.append(frozenset(cs))
    return list(set(out))

def solve_box(W,H):
    pl=placements_in(0,0,W,H)
    ee=set((x,y) for y in range(H) for x in range(W) if x%2==0 and y%2==0)
    sols=[]
    def rec(i,used,chosen):
        if len(chosen)==len(ee)//3:
            if all(c in used for c in ee): sols.append(list(chosen))
            return
        # pick first uncovered ee cell
        rem=[c for c in ee if c not in used]
        if not rem: return
        c=rem[0]
        for p in pl:
            if c in p and not (p & used):
                rec(i+1,used|p,chosen+[p])
    rec(0,frozenset(),[])
    return sols

for W,H in [(4,6),(6,4),(6,6),(4,4),(3,6),(6,3),(2,4),(4,2),(4,8)]:
    s=solve_box(W,H)
    print(W,H,len(s))
    if s: print("  sample:", sorted(sorted(p) for p in s[0]))

print("---- extra")
for W,H in [(4,5),(3,5),(5,4),(5,3),(3,4),(3,3),(4,3),(2,6),(2,5),(2,3),(3,2),(6,5)]:
    s=solve_box(W,H)
    print(W,H,len(s))
    if s: print("  sample:", sorted(sorted(p) for p in s[0]))
