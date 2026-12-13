import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for x,y in cur]))
SH=sorted(sh)

def check(a,b,vals):
    # vals dict (i,j)->w, period a in x, b in y
    W=lambda x,y: vals[(x%a,y%b)]
    sums=set()
    for S in SH:
        for tx in range(a):
            for ty in range(b):
                sums.add(sum(W(tx+dx,ty+dy) for dx,dy in S))
    return sums

found=[]
for a,b in [(2,2),(2,3),(3,2),(3,3),(2,4),(4,2),(3,4),(4,3),(2,7),(7,2),(4,4),(3,5),(5,3),(2,5),(5,2)]:
    n=a*b
    for bits in range(1,1<<n):
        vals={}
        for i in range(a):
            for j in range(b):
                vals[(i,j)]=(bits>>(i*b+j))&1
        s=check(a,b,vals)
        if len(s)==1:
            c=s.pop()
            found.append((a,b,bits,c))
            print('periodic coloring',a,b,bin(bits),'const sum',c,flush=True)
    print('done',a,b,flush=True)
