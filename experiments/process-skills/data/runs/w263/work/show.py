import sys
P=[tuple(map(int,l.split())) for l in open('best.txt') if l.strip()]
print("len",len(P))
pos={v:i for i,v in enumerate(P)}
for z in range(9):
    print("z=",z)
    for y in range(8):
        row=""
        for x in range(7):
            if (x,y,z) in pos: row+="%4d"%pos[(x,y,z)]
            else: row+="   ."
        print(row)
