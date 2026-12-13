Q=[]
for j,y in enumerate(range(0,8,2)):
    zs=list(range(8)) if j%2==0 else list(range(7,-1,-1))
    Q += [(y,z) for z in zs]
    if j<3:
        Q += [(y+1,zs[-1])]
# 35 base vertices, induced path in 8x9 torus
P=[]
for i,(y,z) in enumerate(Q):
    s=(3*i)%7
    for k in range(4):
        P.append(((s+k)%7,y,z))
with open('/work/solution.txt','w') as f:
    for x,y,z in P: f.write(f'{x} {y} {z}\n')
print(len(Q),len(P))
