import itertools
exec(open('/work/lanes.py').read().split('best=[]')[0])
best=[]
for p in range(2,7):
    for steps in itertools.product(range(6), repeat=p):
        L,order=lane(list(steps))
        best.append((L,steps,order))
best.sort(key=lambda t:-t[0])
for L,steps,order in best[:5]:
    print(L,steps)
L,steps,order=best[0]
with open('/work/lane_init.txt','w') as f:
    for v in order:
        f.write('%d %d %d\n'%(v[0],v[1],v[2]))
print('wrote',L)
