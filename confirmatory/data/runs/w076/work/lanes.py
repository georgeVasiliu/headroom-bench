import itertools, sys
D=(7,8,9)
def nb(v):
    x,y,z=v
    return [((x+1)%7,y,z),((x-1)%7,y,z),(x,(y+1)%8,z),(x,(y-1)%8,z),(x,y,(z+1)%9),(x,y,(z-1)%9)]

def lane(steps, start=(0,0,0)):
    """walk following cyclic step pattern; return max chord-free prefix"""
    cur=start
    seen={cur}
    order=[cur]
    i=0
    while True:
        s=steps[i%len(steps)]
        i+=1
        cur=nb(cur)[s]
        if cur in seen: break
        # check chords: any earlier vertex except last adjacent?
        prev=order[-1]
        bad=False
        nbs=set(nb(cur))
        for u in order[:-1]:
            if u in nbs:
                bad=True;break
        if bad: break
        order.append(cur); seen.add(cur)
    return len(order), order

best=[]
dirs=range(6)
for p in range(2,7):
    for steps in itertools.product(dirs, repeat=p):
        L,_=lane(list(steps))
        best.append((L,steps))
best.sort(reverse=True)
seen=set()
out=[]
for L,steps in best[:400]:
    key=L
    out.append((L,steps))
print(len(best))
for L,steps in best[:30]:
    print(L,steps)
