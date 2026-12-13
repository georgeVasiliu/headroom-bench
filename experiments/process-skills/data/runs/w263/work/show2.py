P=[tuple(map(int,l.split())) for l in open('best3d.txt') if l.strip()]
print("len",len(P))
pos={v:i for i,v in enumerate(P)}
for z in range(9):
    print("z=",z)
    for y in range(8):
        row=""
        for x in range(7):
            row+=("%4d"%pos[(x,y,z)]) if (x,y,z) in pos else "   ."
        print(row)
# direction runs
d=[]
for i in range(1,len(P)):
    a,b=P[i-1],P[i]
    for k in range(3):
        if a[k]!=b[k]:
            dd=(b[k]-a[k])%[7,8,9][k]
            if dd!=[7,8,9][k]-1: d.append("xyz"[k]+"+")
            else: d.append("xyz"[k]+"-")
            break
print("".join(d))
