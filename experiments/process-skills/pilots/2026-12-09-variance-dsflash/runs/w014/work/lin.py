import random, sys
n=199
def blocked(m):
    B=0; d=1
    while 3*d < n:
        t = m & (m>>d);  B |= t << (3*d)
        t2 = m & (m>>(2*d)); B |= t2 << (3*d)
        d+=1
    return B
def count(m):
    c=0
    for y in range(23):
        for x in range(23):
            if (m>>(x+8*y))&1: c+=1
    return c
def greedy(order):
    m=0;B=0
    for x in order:
        if (B>>x)&1: continue
        m|=1<<x; B=blocked(m)
    return m
best=0;bestm=0
orders=[list(range(n))]
for i in range(9):
    o=list(range(n)); random.shuffle(o); orders.append(o)
for o in orders:
    m=greedy(o); c=count(m)
    if c>best: best=c;bestm=m
sys.stderr.write("greedy best %d\n"%best)
# LNS polish
cur=bestm; curc=best
for it in range(8):
    m=cur
    # remove 1-2 random present points
    bits=[i for i in range(n) if (m>>i)&1]
    for _ in range(random.choice([1,1,2])):
        m &= ~(1<<random.choice(bits))
    o=list(range(n)); random.shuffle(o)

    # refill from m
    B=blocked(m)
    for x in o:
        if (B>>x)&1 or ((m>>x)&1): continue
        m|=1<<x; B=blocked(m)
    c=count(m)
    if c>=curc:
        cur=m; curc=c
        if c>best: best=c;bestm=m
sys.stderr.write("after lns %d\n"%best)
pts=[(x,y) for y in range(23) for x in range(23) if (bestm>>(x+8*y))&1]
print(len(pts))
open('lin_sol.txt','w').write('\n'.join('%d %d'%p for p in pts)+'\n')
