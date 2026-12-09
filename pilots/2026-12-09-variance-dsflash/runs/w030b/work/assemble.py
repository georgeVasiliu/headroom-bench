import sys
# assemble strips: list of (h, yoffset)
parts=[(9,0),(9,9),(9,18),(9,27),(6,36),(5,42)]
out=[]
for h,y0 in parts:
    with open('strip_%d.txt'%h) as f:
        for ln in f:
            t=[int(v) for v in ln.split()]
            cells=[(t[2*i], t[2*i+1]+y0) for i in range(7)]
            out.append(cells)
print(len(out))
with open('sol_strips.txt','w') as f:
    for cells in out:
        f.write(' '.join('%d %d'%(x,y) for (x,y) in cells)+'\n')
